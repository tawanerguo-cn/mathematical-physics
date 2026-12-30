"""Fixed-particle Fock-space checks. Only --write changes the CSV files."""

import argparse
import csv
from functools import cache
from itertools import combinations
import os
from pathlib import Path

for key in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
from scipy import linalg, sparse
from scipy.sparse.linalg import LinearOperator, cg, eigsh


HERE = Path(__file__).resolve().parent
R = 0.6
U0 = 1.5
STEP = 1 / 80


def check(error, bound, label):
    if not (0 <= error <= bound):
        raise ArithmeticError(f"{label}: {error!r} exceeds {bound:g}")


def fields(n):
    # Columns index the cells. Rows are x, y, and optionally a second x edge.
    x = np.zeros((n // 2 - 1, 2))
    x[::2] = 1
    y = 1 - x
    alt = np.array([1, -1])
    modes = dict(x0=x, y0=y, xpi=x * alt, ypi=y * alt)
    if n == 8:
        modes["relative_pi"] = modes["xpi"].copy()
        modes["relative_pi"][2] *= -1
    return modes


def hopping(f, a=0.0, order=0):
    """h(a f), or its derivative at zero. For order 1 return h'(0)/i."""
    n = 2 + 2 * len(f)
    h = np.zeros((n, n), complex)
    for j, row in enumerate(f):
        for z, field in enumerate(row):
            base = 2 + 2 * j
            to = z if j == 1 else 1 - z
            if order == 0:
                h[z, base + z] += 1
            h[z, base + to] += R * (1j * field) ** order * np.exp(1j * a * field)
    h += h.conj().T
    return h.imag if order == 1 else (h.real if a == 0 else h)


@cache
def basis(n, k):
    states = np.array(list(combinations(range(n), k)))
    occupied = np.zeros((len(states), n))
    occupied[np.arange(len(states))[:, None], states] = 1
    return states, occupied


@cache
def transitions(n, k):
    states, _ = basis(n, k)
    indices = {tuple(row): i for i, row in enumerate(states)}
    entries = []
    for col, row in enumerate(states):
        for pos, source in enumerate(row):
            rest = tuple(np.delete(row, pos))
            for target in range(n):
                if target in rest:
                    continue
                out = tuple(sorted((*rest, target)))
                sign = (-1) ** (pos + out.index(target))
                entries.append((indices[out], col, target, source, sign))
    return np.array(entries).T


def lift(h, k):
    row, col, i, j, sign = transitions(len(h), k)
    size = len(basis(len(h), k)[0])
    mat = sparse.csr_matrix((h[i, j] * sign, (row, col)), shape=(size, size))
    mat.eliminate_zeros()
    return mat


@cache
def onsite(n, k, l):
    up = basis(n, k)[1] - 0.5
    down = basis(n, l)[1] - 0.5
    return (up @ down.T).ravel()


def sector(h, k, u=0.0, repulsive=False):
    """Attraction: (k,k), h,h. Repulsion: (k,n-k), h,conj(h)."""
    n = len(h)
    l = n - k if repulsive else k
    up = lift(h, k)
    down = lift(h.conj(), l) if repulsive else up
    mat = sparse.kronsum(down, up, format="csr")
    if u:
        mat += sparse.diags((u if repulsive else -u) * onsite(n, k, l))
    return mat


def matrix_checks(n, k, modes):
    # A mixed, finite, complex field probes the Shiba sign and gauge conventions.
    f = sum(a * mode for a, mode in zip((0.31, 0.22, -0.13, 0.41, 0.27), modes.values()))
    h = hopping(f, 1.0)
    attr = sector(h, k, U0)
    rep = sector(h, k, U0, repulsive=True)
    states, occ = basis(n, k)
    holes = {tuple(row): i for i, row in enumerate(basis(n, n - k)[0])}
    target = [holes[tuple(np.flatnonzero(1 - v))] for v in occ]
    eta = np.where(np.arange(n) < 2, -1, 1)
    sign = np.prod((eta * (-1) ** np.arange(n))[states], axis=1)
    transform = sparse.csr_matrix((sign, (target, np.arange(len(states)))), shape=(len(states),) * 2)
    shiba = sparse.kron(sparse.eye(len(states)), transform, format="csr")
    shiba_err = abs(shiba @ attr @ shiba.T - rep).max()
    phi = 0.17 * (-1) ** np.arange(n)
    phase = np.exp(1j * (occ @ phi))
    gauge = sparse.diags(np.kron(phase, phase))
    shifted = sector(hopping(f + 0.34 * modes["xpi"], 1.0), k, U0)
    gauge_err = abs(gauge @ attr @ gauge.conjugate() - shifted).max()
    check(max(shiba_err, gauge_err), 5e-13, "finite-field matrix identity")
    return shiba_err, gauge_err


def ground(n, k, u):
    h0 = hopping(fields(n)["x0"])
    H = sector(h0, k, u)
    start = np.random.default_rng(2049 + k).standard_normal(H.shape[0])
    vals, vecs = eigsh(H, k=2, which="SA", v0=start, tol=1e-13, ncv=40)
    e, psi = vals[0], vecs[:, 0]
    check(np.linalg.norm(H @ psi - e * psi), 2e-11, "eigenvector residual")
    gap = vals[1] - e
    if gap < 1e-7:
        raise ArithmeticError(f"unresolved ground state: {gap=}")
    return H, e, psi, gap


def response(data, k, f):
    H, e, psi, _ = data
    y = sector(hopping(f, order=1), k) @ psi
    diam = psi @ (sector(hopping(f, order=2), k) @ psi)
    check(abs(psi @ y), 1e-12, "current expectation")

    def regularized(v):
        return H @ v - e * v + psi * (psi @ v)

    op = LinearOperator(H.shape, matvec=regularized, dtype=float)
    sol, info = cg(op, y, rtol=2e-13, atol=2e-14)
    if info:
        raise ArithmeticError(f"CG failed: {info=}")
    check(np.linalg.norm(regularized(sol) - y), 2e-11, "resolvent residual")
    return diam, 2 * (y @ sol)


def second(fun):
    # Seven-point central difference, also used for vector-valued energies.
    s = STEP
    delta = -490 * fun(0)
    for j, weight in enumerate((270, -27, 2), 1):
        delta += weight * (fun(j * s) + fun(-j * s))
    return delta / (180 * s * s)


def slater(orbitals):
    return np.linalg.det(orbitals[basis(*orbitals.shape)[0]])


def project(h):
    """Slater compression of the physical attraction vs. squared density differences."""
    n = len(h)
    eig, vec = np.linalg.eigh(h)
    check(max(abs(eig[2:-2])), 2e-13, "flat eigenvalues")
    sea, flat = vec[:, :2], vec[:, 2:-2]
    vacuum = slater(sea)
    pair = np.column_stack([slater(np.column_stack((sea, v))) for v in flat.T])
    vacuum = np.kron(vacuum, vacuum)
    pair = np.kron(pair, pair)
    v = -np.vdot(vacuum, onsite(n, 2, 2) * vacuum).real
    compressed = -pair.conj().T @ (onsite(n, 3, 3)[:, None] * pair)
    p = np.sum(abs(flat) ** 2, axis=1)
    eye = np.eye(n - 4)
    squares = np.zeros_like(compressed)
    for row in flat:
        density = np.outer(row.conj(), row)
        diff = np.kron(density, eye) - np.kron(eye, density)
        squares += 0.5 * (diff @ diff)
    err = max(abs(v + p @ p / 4), np.max(abs(compressed - v * np.eye(len(compressed)) - squares)))
    check(err, 2e-12, "projection identity")
    return np.array([v, np.linalg.eigvalsh(compressed)[0] - v]), err


def free_curvature(f):
    eig, vec = np.linalg.eigh(hopping(f))
    sea, rest = vec[:, :2], vec[:, 2:]
    current = rest.T @ hopping(f, order=1) @ sea
    diam = np.trace(sea.T @ hopping(f, order=2) @ sea)
    return 2 * diam - 4 * np.sum(current**2 / (eig[2:, None] - eig[:2]))


def weak_checks(n, modes, weak, limits):
    # k=2 is the filled sea with no flat-band pairs. k=3 adds one pair.
    us = np.array([0.08, 0.04, 0.02, 0.01])
    blocks = [(ground(n, 2, u), ground(n, 3, u)) for u in us]
    weights = np.linalg.solve(np.vander(us, increasing=True).T, [1, 0, 0, 0])
    for name, f in modes.items():
        _, err = project(hopping(f, 0.37))
        projected = second(lambda a: project(hopping(f, a))[0])
        free = free_curvature(f)
        slopes = []
        for u, (vacuum, one) in zip(us, blocks, strict=True):
            d0, p0 = response(vacuum, 2, f)
            d1, p1 = response(one, 3, f)
            cv, cp = d0 - p0, d1 - p1
            slopes.append([(cv - free) / u, (cp - cv) / u])
            weak.append(dict(sites=n, field=name, U=u, free=free, vacuum=cv, one_pair=cp,
                             vacuum_slope=slopes[-1][0], excess_slope=slopes[-1][1]))
        extrapolated = weights @ slopes
        check(max(abs(projected - extrapolated)), 5e-8, "weak-coupling extrapolation")
        limits.append(dict(sites=n, field=name, vacuum_projected=projected[0],
                           vacuum_extrapolated=extrapolated[0], excess_projected=projected[1],
                           excess_extrapolated=extrapolated[1], projection_error=err))


def calculate():
    sectors, curvatures, weak, limits = [], [], [], []
    for n in (6, 8):
        S = (n - 4) // 2
        modes = fields(n)
        blocks = {m: ground(n, n // 2 + m, U0) for m in range(-S, S + 1)}
        for m, (H, e, _, gap) in blocks.items():
            k = n // 2 + m
            err_s, err_g = matrix_checks(n, k, modes)
            check(abs(e - blocks[S][1]), 1e-11, "multiplet energies")
            sectors.append(dict(sites=n, m=m, k=k, dim=H.shape[0], E=e, gap=gap,
                                shiba_error=err_s, gauge_error=err_g))
        for name, f in modes.items():
            pieces = {m: response(data, n // 2 + m, f) for m, data in blocks.items()}
            c = {m: a - b for m, (a, b) in pieces.items()}
            for m, (diam, para) in pieces.items():
                predicted = c[S] + (S**2 - m**2) / (2 * S - 1) * (c[S - 1] - c[S])
                check(abs(c[m] - predicted), 2e-10, "spin interpolation")
                if name == "xpi":
                    check(abs(c[m]), 2e-10, "pure gauge")
                fd = ""
                if n == 6:
                    def energy(a):
                        mat = sector(hopping(f, a), n // 2 + m, U0, repulsive=True)
                        return linalg.eigvalsh(mat.toarray(), subset_by_index=(0, 0))[0]

                    fd = second(energy)
                    check(abs(c[m] - fd), 3e-8, "repulsive finite difference")
                curvatures.append(dict(sites=n, field=name, m=m, diam=diam, para=para,
                                       curvature=c[m], predicted=predicted, repulsive_fd=fd))
        if n == 8:
            for name in ("x0", "relative_pi"):
                vals = [row["curvature"] for row in curvatures
                        if row["sites"] == n and row["field"] == name]
                if max(vals) - min(vals) < 1e-4:
                    raise ArithmeticError(f"trivial interpolation test: {name}")

        weak_checks(n, modes, weak, limits)
    return {"sectors.csv": sectors, "curvatures.csv": curvatures,
            "weak.csv": weak, "limits.csv": limits}


def compare(path, rows, write):
    if write:
        with path.open("w", encoding="utf-8", newline="") as out:
            writer = csv.DictWriter(out, fieldnames=list(rows[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    with path.open(encoding="utf-8", newline="") as src:
        reader = csv.DictReader(src)
        if reader.fieldnames != list(rows[0]):
            raise ValueError(f"unexpected header: {path.name}")
        for i, (saved, actual) in enumerate(zip(reader, rows, strict=True), 2):
            if None in saved:
                raise ValueError(f"{path.name}:{i}: extra column")
            for key, value in actual.items():
                label = f"{path.name}:{i}:{key}"
                if isinstance(value, (float, np.floating)):
                    tol = 3e-8 if key == "repulsive_fd" else 2e-9
                    check(abs(float(saved[key]) - value), tol, label)
                elif str(value) != saved[key]:
                    raise ValueError(label)
    print(f"{path.name}: {len(rows)} rows verified")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="replace tables before comparing")
    args = parser.parse_args()
    for name, rows in calculate().items():
        compare(HERE / name, rows, args.write)
