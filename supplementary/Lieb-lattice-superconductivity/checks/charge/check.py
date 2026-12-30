"""Three-cell Lieb quotient. Recompute and compare in memory unless --write is given."""

import argparse
import csv
from functools import cache
from itertools import combinations
import os
from pathlib import Path
from time import perf_counter

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import lobpcg


HERE = Path(__file__).resolve().parent
R = 0.6
US = (0.08, 0.04, 0.02, 0.01)
DELTA = np.sqrt(2 * (1 - R + R**2))
E0 = -2 * (np.sqrt(2) * (1 + R) + 2 * DELTA)


def check(error, tolerance, name):
    if not 0 <= error <= tolerance:
        raise ArithmeticError(f"{name}: {error!r} exceeds {tolerance:g}")


@cache
def lattice():
    h = np.zeros((9, 9))
    for z in range(3):
        h[z, 3 + z] = h[z, 6 + z] = 1
        h[z, 3 + (z + 1) % 3] = h[z, 6 + (z - 1) % 3] = R
    h += h.T
    eig, orbitals = np.linalg.eigh(h)
    positive = [DELTA, DELTA, np.sqrt(2) * (1 + R)]
    spectrum = np.r_[-np.array(positive[::-1]), np.zeros(3), positive]
    check(max(abs(eig - spectrum)), 1e-13, "one-body spectrum")
    flat = orbitals[:, 3:6]
    p = flat @ flat.T
    check(max(abs(p.diagonal() - np.repeat([0, 0.5, 0.5], 3))), 1e-13, "flat weights")
    if not np.all(abs(p[3:6, 6:9]) > 0.1):
        raise ArithmeticError("flat-band overlap graph is missing a cross edge")
    return h, orbitals


@cache
def single_spin(k):
    """Physical occupation basis, hopping and free ground-state Slater columns."""
    h, orbitals = lattice()
    states = list(combinations(range(9), k))
    bits = [sum(1 << i for i in occupied) for occupied in states]
    index = {mask: j for j, mask in enumerate(bits)}
    densities = np.full((len(bits), 9), -0.5)
    entries = []
    for j, occupied in enumerate(states):
        densities[j, list(occupied)] += 1
        for a in occupied:
            for b in np.flatnonzero(h[a]).tolist():
                if bits[j] & (1 << b):
                    continue
                # Count the occupied orbitals strictly between source and target.
                lo, hi = sorted((a, b))
                between = (1 << hi) - (1 << (lo + 1))
                sign = (-1) ** (bits[j] & between).bit_count()
                i = index[bits[j] ^ (1 << a) ^ (1 << b)]
                entries.append((i, j, sign * h[a, b]))
    rows, cols, data = zip(*entries)
    hopping = sparse.csr_matrix((data, (rows, cols)), shape=(len(bits),) * 2)
    check(abs(hopping - hopping.T).max(), 1e-14, "Hermitian hopping")
    slaters = []
    for flat in combinations(range(3, 6), k - 3):
        occupied = orbitals[:, (0, 1, 2) + flat]
        slaters.append(np.linalg.det(occupied[np.array(states)]))
    return hopping, densities, np.column_stack(slaters)


@cache
def sector(up, down):
    hu, nu, fu = single_spin(up)
    hd, nd, fd = single_spin(down)
    h0 = sparse.kronsum(hd, hu, format="csr")
    w = (nu @ nd.T).ravel()
    free = np.kron(fu, fd)
    check(np.linalg.norm(free.T @ free - np.eye(free.shape[1])), 1e-12, "Slater overlap")
    check(np.linalg.norm(h0 @ free - E0 * free), 1e-12, "free eigenspace")
    projected = np.linalg.eigvalsh(free.T @ (w[:, None] * free))
    return h0, w, free, projected


def solve(model, up, down, u):
    h0, w, free, projected = sector(up, down)
    sign = {"rep": 1, "attr": -1}[model]
    h = h0 + sparse.diags(sign * u * w, format="csr")
    # Follow the entire low cluster, including accidental degeneracies.
    values, v = lobpcg(h, free.copy(), largest=False, tol=1e-11, maxiter=90)
    values = np.atleast_1d(values)
    v = v.reshape(free.shape)
    check(np.linalg.norm(v.T @ v - np.eye(len(values))), 1e-12, "Ritz overlap")
    residual = np.linalg.norm(h @ v - v * values)
    check(residual, 1e-10, "low-cluster residual")
    # Min-max bounds the first omitted eigenvalue from below, even with interactions.
    if not max(values) + 2 * residual < E0 + DELTA - 9 * u / 4:
        raise ArithmeticError("low cluster is not separated from omitted states")
    return dict(model=model, up=up, down=down, u=u, dim=len(w), cluster=len(values),
                E=min(values), E_top=max(values), residual=residual,
                first_order=min(sign * projected))


def observables(energies):
    def rep(n):
        return energies["rep", (n + 1) // 2, n // 2]

    ref = rep(9)
    balanced = energies["attr", 4, 4]
    return {
        "rep_d1": rep(10) - ref,
        "rep_d2_per_particle": (rep(11) - ref) / 2,
        "rep_d3_per_particle": (rep(12) - ref) / 3,
        "rep_charge": rep(10) + rep(8) - 2 * ref,
        "attr_add": energies["attr", 5, 4] - balanced,
        "attr_remove": energies["attr", 4, 3] - balanced,
        "attr_spin": energies["attr", 5, 3] - balanced,
        "rep_N10_spin_split": energies["rep", 6, 4] - rep(10),
    }


def calculate():
    sectors = [("rep", (n + 1) // 2, n // 2) for n in range(6, 13)]
    sectors += [("rep", 6, 3), ("rep", 6, 4)]
    sectors += [("attr", 4, 4), ("attr", 5, 4), ("attr", 4, 3), ("attr", 5, 3)]
    raw, slopes = [], []
    for u in US:
        rows = {key: solve(*key, u) for key in sectors}
        raw.extend(rows.values())
        e = {key: row["E"] for key, row in rows.items()}
        for model, up, down in sectors:
            if model == "attr":
                opposite = ("rep", *sorted((up, 9 - down), reverse=True))
                check(abs(e[model, up, down] - e[opposite]), 2e-12, "Shiba")
            elif up + down < 9:
                check(abs(e[model, up, down] - e["rep", 9 - down, 9 - up]),
                      2e-12, "particle-hole symmetry")
        check(abs(e["rep", 6, 3] - e["rep", 5, 4]), 2e-12, "half-filled spin multiplet")
        if e["rep", 6, 4] < e["rep", 5, 5] - 2e-12:
            raise ArithmeticError("spin-sector nesting failed at N=10")
        slopes.append({name: gap / u for name, gap in observables(e).items()})

    projected = observables({key: row["first_order"] for key, row in rows.items()})
    weights = np.linalg.solve(np.vander(US, increasing=True).T, [1, 0, 0, 0])
    results = []
    expected = {"rep_charge": 0.5, "attr_spin": 0.5, "rep_N10_spin_split": 0.0}
    for name, value in projected.items():
        check(abs(value - expected.get(name, 0.25)), 1e-12, f"{name} projected coefficient")
        samples = {f"u_{u:.2f}": s[name] for u, s in zip(US, slopes, strict=True)}
        extrapolated = weights @ list(samples.values())
        check(abs(extrapolated - value), 5e-8, f"{name} extrapolation")
        results.append(dict(observable=name, projected=value, **samples, extrapolated=extrapolated))
    return {"sectors.csv": raw, "slopes.csv": results}


def compare(path, rows, write):
    if write:
        with path.open("w", encoding="utf-8", newline="") as out:
            writer = csv.DictWriter(out, fieldnames=list(rows[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    with path.open(encoding="utf-8", newline="") as src:
        saved = csv.DictReader(src)
        if saved.fieldnames != list(rows[0]):
            raise ValueError(f"unexpected header in {path.name}")
        for i, (record, actual) in enumerate(zip(saved, rows, strict=True), 2):
            if None in record:
                raise ValueError(f"{path.name}:{i}: extra column")
            for key, value in actual.items():
                label = f"{path.name}:{i}:{key}"
                if isinstance(value, (float, np.floating)):
                    if key == "residual":
                        check(float(record[key]), 1e-10, label)
                    tol = 2e-10 if path.name == "slopes.csv" or key == "residual" else 2e-12
                    check(abs(float(record[key]) - value), tol, label)
                elif record[key] != str(value):
                    raise ValueError(label)
    print(f"{path.name}: {len(rows)} rows verified")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="replace both CSV tables before comparing")
    args = parser.parse_args()
    start = perf_counter()
    for filename, rows in calculate().items():
        compare(HERE / filename, rows, args.write)
    print(f"Calculation and comparison: {perf_counter() - start:.2f} s")
