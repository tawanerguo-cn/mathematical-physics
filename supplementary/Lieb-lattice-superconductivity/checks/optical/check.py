"""Recalculate the optical checks in memory. Only --write updates the CSV files."""

import argparse
import csv
from itertools import combinations
import os
from pathlib import Path
from time import perf_counter

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np


HERE = Path(__file__).resolve().parent
R = 0.6
US = (0.08, 0.04, 0.02, 0.01)
POL = np.array([[1, -1], [1, 1]]) / np.sqrt(2)


def check(error, tol, label):
    if not 0 <= error <= tol:
        raise ArithmeticError(f"{label}: {error!r} exceeds {tol}")


def grid(L):
    return (2 * np.pi / L) * np.indices((L, L)).reshape(2, -1)


def coefficients(k, r):
    x, y = abs(1 + r * np.exp(1j * k))**2
    mu = np.mean(x * y / (x + y)**2)
    a0 = 0.5 - (1 - r**2) * np.mean(1 / (x + y)) / (4 * mu)
    return 2 * mu, a0


def expected_j2(m, ell, gap, a0, a):
    """Squared current divided by M U^2, with gap in units of U."""
    filling = ell * (m - ell) / (m * (m - 1))
    return 4 * filling * gap**2 * (0.5 - gap) * (a - a0)**2


def bonds(L, a):
    """Return h and the two real antisymmetric matrices (d h / d A_j) / i.

    L=None denotes the two-cell quotient with a minus sign on y cross bonds.
    """
    m = 2 if L is None else L**2
    h = np.zeros((3 * m, 3 * m))
    j = np.zeros((2, 3 * m, 3 * m))
    for z in range(m):
        for axis in range(2):
            if L is None:
                neighbor, sign = 1 - z, (-1)**axis
            else:
                x, y = divmod(z, L)
                neighbor = ((x + 1) % L * L + y, x * L + (y + 1) % L)[axis]
                sign = 1
            for other, shift, hop in ((z, 0, 1), (neighbor, 1, sign * R)):
                b = (1 + axis) * m + other
                h[z, b] += hop
                j[axis, z, b] += (shift - a) * hop
    return h + h.T, j - j.transpose(0, 2, 1)


def lift(mat, n):
    """One-body operator in the n-fermion determinant basis."""
    states = list(combinations(range(len(mat)), n))
    index = {state: i for i, state in enumerate(states)}
    out = np.zeros((len(states), len(states)))
    for j, state in enumerate(states):
        for src in state:
            out[j, j] += mat[src, src]
            for dst in range(len(mat)):
                if dst in state:
                    continue
                lo, hi = sorted((src, dst))
                sign = (-1)**sum(lo < z < hi for z in state)
                i = index[tuple(sorted((set(state) - {src}) | {dst}))]
                out[i, j] += sign * mat[dst, src]
    return out


def both(mat):
    eye = np.eye(len(mat))
    return np.kron(mat, eye) + np.kron(eye, mat)


def two_cell():
    """Full finite-U spectrum on six sites with a real boundary twist."""
    h, _ = bonds(None, 0)
    gap, a0 = coefficients(np.array([[0, np.pi], [np.pi, 0]]), R)

    def sector(up, down):
        x, y = lift(h, up), lift(h, down)
        h0 = np.kron(x, np.eye(len(y))) + np.kron(np.eye(len(x)), y)

        def occupations(n):
            return np.array([[int(i in state) - 0.5 for i in range(6)]
                             for state in combinations(range(6), n)])

        w = occupations(up) @ occupations(down).T
        return h0, -np.diag(w.ravel())

    h0, v = sector(3, 3)
    h1, w = sector(4, 2)
    rows = []
    for u in US:
        e, p = np.linalg.eigh(h0 + u * v)
        check(np.linalg.norm((h0 + u * v) @ p - p * e), 2e-11, "eigensystem")
        spin = (np.linalg.eigvalsh(h1 + u * w)[0] - e[0]) / u
        freq = (e[1] - e[0]) / u
        # At this r the first excited state is simple and below the spin threshold.
        if not 0 < freq < (e[2] - e[0]) / u < spin < (e[4] - e[0]) / u:
            raise ArithmeticError("unexpected order of low levels")
        check(abs((e[3] - e[0]) / u - spin), 2e-10, "spin partner")
        for a in (0.0, 0.5):
            _, j = bonds(None, a)
            jm, jp = [both(lift(mat, 3)) for mat in np.einsum("ij,jkl->ikl", POL, j)]
            vm, vp = [p[:, 1:4].T @ op @ p[:, 0] / (u * np.sqrt(2)) for op in (jm, jp)]
            dark = np.linalg.norm(np.r_[vm[1:], vp])
            check(dark, 1e-10, "dark low-energy transitions")
            rows.append(dict(u=u, a=a, omega_U=freq, spin_U=spin, J2_MU2=vm[0]**2,
                             W_piU=vm[0]**2 / freq, dark_norm=dark))
    weights = np.linalg.solve(np.vander(US, increasing=True).T, [1, 0, 0, 0])
    for a in (0.0, 0.5):
        j2 = expected_j2(2, 1, gap, a0, a)
        for key, value in dict(omega_U=gap, spin_U=0.5, J2_MU2=j2, W_piU=j2 / gap).items():
            intercept = weights @ [row[key] for row in rows if row["a"] == a]
            check(abs(intercept - value), 2e-8, f"two-cell extrapolation {key}")
    return rows


def square(L, ell):
    """First-order degenerate perturbation theory, using the three-band hopping."""
    m = L**2
    h, _ = bonds(L, 0)
    e, u = np.linalg.eigh(h)
    flat = slice(m, 2 * m)
    check(np.linalg.norm(e[flat]), 1e-12, "zero band")
    groups = np.arange(3 * m) // m
    interband = groups[:, None] != groups[None, :]
    denom = e[None, :] - e[:, None]
    n = []
    for orbital in u:
        f = lift(np.outer(orbital[flat], orbital[flat]), ell)
        n.append(f + (orbital[:m] @ orbital[:m] - 0.5) * np.eye(len(f)))
    v = -sum(np.kron(nx, nx) for nx in n)
    levels, vecs = np.linalg.eigh(v)
    g = vecs[:, 0]
    if levels[1] - levels[0] < 1e-8:
        raise ArithmeticError("first-order ground state is not simple")
    gap, a0 = coefficients(grid(L), R)

    def current(mat):
        # Parallel transport of each entire band. du/dA = i u s.
        k = u.T @ mat @ u
        check(np.linalg.norm(k[flat, flat]), 1e-12, "free intraband current")
        s = np.divide(k, denom, out=np.zeros_like(k), where=interband)
        deriv = u @ s
        out = np.zeros_like(v)
        for orbital, change, nx in zip(u, deriv, n, strict=True):
            df = np.outer(orbital[flat], change[flat])
            dn = lift(df - df.T, ell)
            out -= np.kron(dn, nx) + np.kron(nx, dn)
        return out @ g / np.sqrt(m)

    rows = []
    for a in (0.0, 0.5, a0):
        _, j = bonds(L, a)
        jm, jp = [current(mat) for mat in np.einsum("ij,jkl->ikl", POL, j)]
        j2 = jm @ jm
        predicted = expected_j2(m, ell, gap, a0, a)
        residual = np.linalg.norm(v @ jm - (levels[0] + gap) * jm)
        check(residual, 1e-12, "optical eigenvector")
        check(np.linalg.norm(jp), 1e-12, "symmetric polarization")
        check(abs(j2 - predicted), 1e-12, "current coefficient")
        if a == a0:
            check(np.linalg.norm(jm), 1e-12, "zero of antisymmetric current")
        else:
            measured = (jm @ v @ jm) / j2 - levels[0]
            check(abs(measured - gap), 1e-12, "optical energy")
            rows.append(dict(L=L, ell=ell, a=a, a_star=a0, dim=len(v), omega_U=measured,
                             J2_MU2=j2, expected=predicted, W_piU=j2 / measured,
                             plus_norm=np.linalg.norm(jp), residual=residual))
    return rows


def density(L, r):
    """Derivative of the optical density form factor on an interpolated mesh."""
    k = grid(L)
    gap, a0 = coefficients(k, r)

    def flat(k):
        f, g = 1 + r * np.exp(1j * k)
        return np.array([g, -f]) / np.sqrt(abs(f)**2 + abs(g)**2)

    def amplitude(q):
        z = flat(k + q[:, None]) * flat(k).conj() / L
        lam, vecs = np.linalg.eigh(z @ z.conj().T)
        v = vecs[:, 0] * vecs[0, 0].conj() / abs(vecs[0, 0])
        return np.sqrt(lam[0]) * np.vdot(v, np.exp(-1j * a * q))

    def derivative(direction):
        h = 0.0005
        q = h * direction
        return (8 * (amplitude(q) - amplitude(-q)) - amplitude(2*q) + amplitude(-2*q)) / (12*h)

    rows = []
    for a in (0.0, 0.5, a0):
        minus, plus = map(derivative, POL)
        target = 1j * np.sqrt(0.5 - gap) * (a0 - a)
        check(abs(minus - target), 1e-9, "antisymmetric density derivative")
        check(abs(plus), 1e-9, "symmetric density derivative")
        rows.append(dict(L=L, r=r, a=a, a_star=a0, omega_U=gap, slope2=abs(minus)**2,
                         expected=abs(target)**2, error=abs(minus - target), plus_abs=abs(plus)))
    return rows


def compare(name, rows, write):
    path = HERE / name
    if write:
        with path.open("w", encoding="utf-8", newline="") as out:
            writer = csv.DictWriter(out, fieldnames=list(rows[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    with path.open(encoding="utf-8", newline="") as src:
        saved = csv.DictReader(src)
        if saved.fieldnames != list(rows[0]):
            raise ValueError(f"unexpected header in {name}")
        for i, (record, actual) in enumerate(zip(saved, rows, strict=True), 2):
            if None in record:
                raise ValueError(f"{name}:{i}: extra column")
            for key, value in actual.items():
                tol = {"two_cell.csv": 2e-10, "square.csv": 2e-12, "density.csv": 1e-9}[name]
                check(abs(float(record[key]) - value), tol, f"{name}:{i}:{key}")
    print(f"{name}: {len(rows)} rows verified")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="replace CSV files before comparing")
    args = parser.parse_args()
    start = perf_counter()
    compare("two_cell.csv", two_cell(), args.write)
    compare("square.csv", [row for L, ell in ((2, 1), (2, 2), (2, 3), (3, 1))
                           for row in square(L, ell)], args.write)
    compare("density.csv", [row for r in (0.2, 0.6, 0.8) for L in (3, 8, 32, 64)
                            for row in density(L, r)], args.write)
    print(f"Calculation and comparison: {perf_counter() - start:.2f} s")
