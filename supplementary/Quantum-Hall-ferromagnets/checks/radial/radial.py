"""Small-sphere checks of compact radial Slater textures. Python >=3.10, NumPy."""

import argparse
import sys
from fractions import Fraction
from math import comb, sqrt
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from check import ATOL, archive, check, coulomb  # sets BLAS thread count before NumPy
import numpy as np


def spin_waves(m):
    """Use exact fractions for all energies divided by g C_m."""
    M = m + 1
    a = [Fraction(comb(2 * k, k), 4**k) for k in range(M)]
    b, energies = Fraction(1), []
    for ell in range(M):
        if ell:
            b *= Fraction(M - ell, M + ell)
        p = [b * Fraction(comb(ell, k) * comb(ell + k, k), comb(m, k))
             for k in range(ell + 1)]
        mean = Fraction(ell * (ell + 1), m + 2)
        check(sum(p) == 1, (m, ell, "normalization"))
        check(sum(k * w for k, w in enumerate(p)) == mean, (m, ell, "mean"))
        e = sum((1 - a[k]) * w for k, w in enumerate(p))
        check(e == mean / 2 if ell <= 1 else 0 < e < mean / 2, (m, ell, "energy"))
        energies.append(float(e))
    return np.array(energies)


def hs2(a):
    return np.vdot(a, a).real


def generators(m):
    l = np.arange(m)
    jm = np.diag(np.sqrt((l + 1) * (m - l)), -1)
    jz = np.diag(m / 2 - np.arange(m + 1))
    return tuple(np.kron(np.eye(2), j) for j in (jm, jm.T, jz))


def textures(m, R, A):
    """The north-pole occupied columns, then add their orbital antipodes."""
    M = m + 1
    l = np.arange(m)
    chi = np.clip(2 * (1 - l / R), 0, 1)
    ratio = sqrt(m * A) * chi / np.sqrt((l + 1) * (m - l))
    b = 1 / np.sqrt(1 + ratio**2)
    a = b * ratio
    t = a**2
    h = -np.diff(np.r_[1., t, 0.])
    check(h.min() >= -ATOL and abs(h.sum() - 1) < ATOL, (m, R, A, "charge"))
    check(h.max() <= max(1 / A, 27 * A / R**2) + ATOL, (m, R, A, "peak"))
    leak = m * A * np.sum((b[1:] * b[:-1] * np.diff(chi))**2)
    check(leak <= 2 * m * A / R + ATOL, (m, R, A, "cutoff"))
    U = np.zeros((2 * M, m))
    U[l + 1, l] = b
    U[M + l, l] = a
    north = U @ U.T
    yield 1, north, h, leak, t
    full = np.diag(np.repeat([1., 0.], M))
    rot = np.kron(np.eye(2), np.diag((-1.)**np.arange(M))[::-1])
    yield 2, north + rot @ (north - full) @ rot.T, h + h[::-1], leak, t


def half_h1(P, m, energies, compare):
    """Project orbital matrices onto l sectors of the adjoint Casimir, by band."""
    M = m + 1
    bands = []
    for q in (0, 1, -1):
        i = np.arange(max(0, -q), min(M, M - q))
        j = i + q
        casimir = np.diag(m * (m + 2) / 2 - 2 * (m / 2 - i) * (m / 2 - j))
        w = np.sqrt((m - i) * (i + 1) * (m - j) * (j + 1))[:-1]
        casimir -= np.diag(w, 1) + np.diag(w, -1)
        lam, eig = np.linalg.eigh(casimir)
        ell = np.arange(abs(q), M)
        compare("casimir", lam, ell * (ell + 1))
        blocks = P[:, i, :, j].reshape(len(i), 4)
        bands.append(((eig.T @ blocks)**2).sum(axis=1))
    # Both trial projectors are real. The norm check excludes omitted bands.
    compare("bands", sum(band.sum() for band in bands), hs2(P))
    return sum(energies[M - len(band):] @ band for band in bands) / 2


def run():
    cases = {8: (1, 1.), 16: (2, 1.), 24: (3, 1.5), 32: (4, 2.)}
    rows, errors = [], {}
    count = 0
    for m in range(1, max(cases) + 1):
        waves = spin_waves(m)
        count += len(waves)
        if m not in cases:
            continue
        R, A = cases[m]
        M = m + 1
        I = np.eye(M)
        jm, jp, jz = generators(m)
        v = coulomb(m)
        C = M * 2 * 4**m / ((2 * m + 1) * comb(2 * m, m) * sqrt(2 * m))
        for centers, P, h, leak, t in textures(m, R, A):
            def compare(name, actual, expected):
                err = float(np.max(np.abs(actual - expected)))
                errors[name] = max(err, errors.get(name, 0.))
                check(err < ATOL, (m, centers, name, err))

            N = M - centers
            compare("projector", P @ P, P)
            compare("rank", P.trace(), N)
            Q = np.eye(2 * M) - P
            em, ep = hs2(Q @ jm @ P), hs2(Q @ jp @ P)
            D = sum(hs2(j @ P - P @ j) for j in ((jp + jm) / 2, (jp - jm) / 2j, jz))
            compare("ladder", em - ep, 2 * np.trace(P @ jz))
            compare("Jz", 2 * np.trace(P @ jz), -centers * m + 2 * np.arange(M) @ h)
            compare("leak", em, leak if centers == 1 else 2 * leak + m - 2 * t.sum())
            compare("D", D, centers * (m + 2 * leak - 2 * hs2(t)))
            check(D <= centers * (m + 4 * m * A / R) + ATOL, (m, centers, "D bound"))

            P = P.reshape(2, M, 2, M)
            n = P[0, :, 0, :] + P[1, :, 1, :]
            hole = I - n
            compare("hole", hole, np.diag(h))
            half = half_h1(P, m, C * waves, compare)
            exchange = np.einsum("abcd,sdta,tcsb->", v, P, P) / 2
            connected = C * N / 2 - exchange
            compare("connected", connected, half)
            bound = C * D / (4 * (m + 2))
            check(-ATOL < connected <= bound + ATOL, (m, centers, "exchange bound"))
            uniform = centers**2 / sqrt(2 * m)
            hartree = np.einsum("abcd,ca,db->", v, hole, hole) / 2 - uniform
            check(hartree > -ATOL, (m, centers, "Hartree"))
            direct = np.einsum("abcd,ca,db->", v, n, n) / 2
            total = direct - exchange - M * sqrt(2 / m) * (N - M / 2) + C * N / 2 - uniform
            compare("W", total, hartree + half)
            rows.append(dict(m=m, R=R, A=A, centers=centers, N=N, peak=h.max(),
                             E_minus=em, E_plus=ep, D=D, connected=connected,
                             half_H1=half, bound=bound, hartree_W=hartree, trial_W=total))
    print(f"exact single-wave sectors: {count}")
    print("max absolute errors:", errors)
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="regenerate the table")
    args = parser.parse_args()
    archive("radial/radial.csv", run(), args.write)
