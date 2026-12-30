"""Direct theta-orbital rank checks for the torus three-body and pin constraints."""

import argparse
import csv
import os
from fractions import Fraction
from itertools import combinations
from math import comb
from pathlib import Path

# Run as a fresh Python process so these apply before BLAS is loaded.
for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS",
            "VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np


TORI = (("A", 0.29 + 1.14j, 0.0, 0.0), ("B", -0.37 + 0.98j, 0.17, -0.21))
PINS = ((-0.12, 0.07), (0.22, -0.19), (0.32, 0.29),
        (-0.39, -0.27), (0.11, 0.41), (-0.42, 0.19))
GRID = tuple((x / 12, y / 12) for x in range(-5, 6, 2) for y in range(-5, 6, 2))


def jets(length, torus, points, order):
    """Return weighted values of (d/dz / (2 pi i L))^k f_j at x + y tau."""
    _, tau, alpha, beta = torus
    x, y = np.array(points).T[:, :, None, None]
    u = length * np.arange(-4, 5)[:, None] + np.arange(length) + alpha
    terms = np.exp(1j * np.pi * tau * u**2 / length
                   + 2j * np.pi * u * (x + y * tau - beta / length)
                   - np.pi * length * tau.imag * y**2)
    return np.array([(terms * (u / length)**k).sum(axis=1) for k in range(order + 1)])


def minors(rows, indices):
    """One column per ordered orbital subset, one row per point."""
    return np.linalg.det(np.stack(rows, axis=-1)[:, indices, :])


def lift(block, active, spectators, basis):
    """Laplace-expand a Slater determinant into contact and spectator minors."""
    k = len(active[0])
    act_index = {a: i for i, a in enumerate(active)}
    spec_index = {b: i for i, b in enumerate(spectators)}
    out = np.zeros((len(block), len(spectators), len(basis)), dtype=complex)
    for col, occupied in enumerate(basis):
        for positions in combinations(range(len(occupied)), k):
            sign = (-1)**(sum(positions) - k * (k - 1) // 2)
            a = tuple(occupied[i] for i in positions)
            b = tuple(j for i, j in enumerate(occupied) if i not in positions)
            out[:, spec_index[b], col] = sign * block[:, act_index[a]]
    return out


def contact_matrices(n, length, torus, max_order):
    basis = list(combinations(range(length), n))
    grid_jets = jets(length, torus, GRID, 2)
    pin_jets = jets(length, torus, PINS, max_order)

    def build(k, rows):
        active = list(combinations(range(length), k))
        spectators = list(combinations(range(length), n - k))
        block = sum(c * minors(derivs, active) for c, derivs in rows)
        lifted = lift(block, active, spectators, basis)
        # Cross-check every sign against the full N-by-N determinant at one
        # contact point, with the spectator orbitals evaluated at fixed points.
        rest = list(grid_jets[0, [5, 16][:n-k], :]) if n > k else []
        weights = (minors([v[None, :] for v in rest], spectators)[0]
                   if rest else np.ones(1))
        full = sum(c * minors([v[:1] for v in derivs] + [v[None, :] for v in rest], basis)
                   for c, derivs in rows)
        np.testing.assert_allclose(weights @ lifted[0], full[0], rtol=1e-11, atol=1e-13)
        return lifted

    triples = build(3, [(1, grid_jets)]).reshape(-1, len(basis))
    # q center derivatives of the pair's relative linear coefficient.
    pairs = [build(2, [(comb(q, h), (pin_jets[h], pin_jets[q + 1 - h]))
                       for h in range(q + 1)]) for q in range(max_order)]
    return triples, pairs


def multiplicities(total, cap=None):
    """Integer partitions in descending order, including () for total zero."""
    if total == 0:
        yield ()
    else:
        for first in range(min(total, cap or total), 0, -1):
            for rest in multiplicities(total - first, first):
                yield (first,) + rest


def measure(matrix):
    sigma = np.linalg.svd(matrix, compute_uv=False)
    sigma /= sigma[0]
    rank = int(np.count_nonzero(sigma > 1e-8))
    if rank != np.count_nonzero(sigma > 1e-11):
        raise ArithmeticError("Rank depends on threshold", sigma)
    return rank, sigma[rank-1], sigma[rank] if rank < len(sigma) else None


def predicted(n, s, t):
    if s < 0:
        return 0
    if s == 0:
        return 2 if n % 2 else 6
    r = 2 * s - t
    answer = Fraction(0)
    for p in range(n // 2 + 1):
        d = n - 2 * p
        if r > 0:
            term = (1 + Fraction(8 * p, r) + Fraction(2 * d, s)) * comb(r + p - 1, p)
        else:
            term = 8 if p else 1 + Fraction(2 * n, s)
        answer += term * comb(s, d)
    if answer.denominator != 1:
        raise ArithmeticError(answer)
    return int(answer)


def check():
    for torus in TORI:
        for n in (3, 4):
            for s in range(-1, 4 if n == 3 else 3):
                length = 2 * n + s
                limit = max(2 * s, 0)
                triples, pairs = contact_matrices(n, length, torus, limit)
                for t in range(limit + 1):
                    for mult in multiplicities(t):
                        rows = [pairs[q][i] for i, m in enumerate(mult) for q in range(m)]
                        matrix = np.vstack([triples] + rows)
                        rank, kept, dropped = measure(matrix)
                        actual = matrix.shape[1] - rank
                        expected = predicted(n, s, t)
                        if actual != expected:
                            raise AssertionError((torus, n, s, mult, actual, expected))
                        yield dict(torus=torus[0], N=n, L=length, s=s, t=t,
                                   multiplicities="+".join(map(str, mult)) or "-",
                                   rows=matrix.shape[0], columns=matrix.shape[1], rank=rank,
                                   nullity=actual, predicted=expected, min_kept=f"{kept:.6e}",
                                   max_dropped="" if dropped is None else f"{dropped:.6e}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--csv", type=Path, help="Write all cases as UTF-8 CSV.")
    args = parser.parse_args()
    results = list(check())
    if args.csv:
        with args.csv.open("w", encoding="utf-8", newline="") as file:
            writer = csv.DictWriter(file, fieldnames=results[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(results)
    print(f"{len(results)} cases matched at both cutoffs.")
    print("Min retained / largest:", min(float(row["min_kept"]) for row in results))
    print("Max discarded / largest:", max(float(row["max_dropped"] or 0) for row in results))
