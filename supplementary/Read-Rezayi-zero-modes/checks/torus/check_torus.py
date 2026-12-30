"""Finite theta-orbital checks for the fermionic k=3 Read-Rezayi torus problem."""

import argparse
import csv
import os
from functools import cache
from itertools import combinations
from math import comb
from pathlib import Path

for variable in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS",
                 "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"

import numpy as np
from scipy.linalg import svd


TORI = (("A", 0.29 + 1.14j, 0.0, 0.0),
        ("B", -0.37 + 0.98j, 0.17, -0.21),
        ("C", 0.29 + 1.14j, 0.31, 0.23))
PINS = ((-0.12, 0.07), (0.22, -0.19), (0.32, 0.29), (-0.39, -0.27),
        (0.11, 0.41), (-0.42, 0.19), (0.06, -0.38))
GRID = tuple((x / 7, y / 7) for x in range(-3, 4) for y in range(-3, 4))
HOLDOUT = ((-0.27, -0.07), (0.08, 0.12), (0.23, 0.37),
           (-0.13, -0.40), (0.38, -0.27), (-0.41, 0.28))
REST = ((0.04, 0.31), (-0.27, -0.32), (0.17, -0.05),
        (-0.33, 0.14), (0.39, -0.41))
SIZES = ((4, 6), (4, 7), (4, 8), (4, 9),
         (5, 8), (5, 9), (5, 10), (6, 9), (6, 10), (6, 11))


def partitions(total, largest=3):
    if total <= 0:
        yield ()
        return
    for m in range(min(largest, total), 0, -1):
        for rest in partitions(total - m, m):
            yield (m,) + rest


def prediction(n, length, labels):
    """At k=3 the genus-one sine sum is five times a Lucas number."""
    if 3 * length < 5 * n:
        return 0  # Separate, sub-dense-flux test.
    assert 3 * length == 5 * n + sum(labels)
    a, b = 2, 1
    for label in labels:
        if label != 3:
            a, b = b, a + b
    return 5 * a


def jets(length, torus, points, count, cutoff):
    """Rows D^h f_j multiplied after differentiation by a common Gaussian."""
    _, tau, alpha, beta = torus
    x, y = np.asarray(points).T[:, :, None, None]
    u = length * np.arange(-cutoff, cutoff + 1)[:, None] + np.arange(length) + alpha
    terms = np.exp(1j * np.pi * tau * u**2 / length
                   + 2j * np.pi * u * (x + y * tau - beta / length)
                   - np.pi * length * tau.imag * y**2)
    return np.stack([(terms * (u / length)**h).sum(axis=1) for h in range(count)], axis=1)


@cache
def subsets(length, size):
    return tuple(combinations(range(length), size))


@cache
def expansion(n, length, size):
    """Indices and signs for Laplace expansion along the first size rows."""
    active = {s: i for i, s in enumerate(subsets(length, size))}
    rest = {s: i for i, s in enumerate(subsets(length, n - size))}
    entries = []
    for col, occupied in enumerate(subsets(length, n)):
        for pos in combinations(range(n), size):
            a = tuple(occupied[i] for i in pos)
            b = tuple(orb for i, orb in enumerate(occupied) if i not in pos)
            sign = (-1)**(sum(pos) - size * (size - 1) // 2)
            entries.append((rest[b], col, active[a], sign))
    return np.asarray(entries).T


def minors(rows):
    """All maximal minors, batched over the first (point) axis."""
    _, size, length = rows.shape
    return np.linalg.det(rows.transpose(0, 2, 1)[:, np.asarray(subsets(length, size)), :])


def contact(n, length, torus, size, points, cutoff):
    """One matrix per contact center. Check signs against full determinants."""
    rows = jets(length, torus, points, size, cutoff)
    active = minors(rows)
    norm = np.linalg.norm(active, axis=1)
    spec, col, part, sign = expansion(n, length, size)
    lifted = np.zeros((len(points), comb(length, n - size), comb(length, n)), complex)
    lifted[:, spec, col] = sign * active[:, part]

    # Test all N-orbital choices at the first point of this group.
    rest = jets(length, torus, REST[:n-size], 1, cutoff)[:, 0] if n > size else rows[0, :0]
    weights = minors(rest[None])[0] if n > size else np.ones(1)
    direct = minors(np.vstack((rows[0], rest))[None])[0]
    error = np.linalg.norm(weights @ lifted[0] - direct) / np.linalg.norm(direct)
    if not error < 1e-11:
        raise ArithmeticError("Laplace expansion failed", n, length, size, error)
    lifted /= norm[:, None, None]
    return lifted, error


def blocks(n, length, torus, cases, cutoff):
    bulk, laplace = contact(n, length, torus, 4, GRID, cutoff)
    pins = {}
    for m in (1, 2, 3):
        indices = sorted({i for labels in cases for i, label in enumerate(labels) if label == m})
        if indices:
            values, err = contact(n, length, torus, 4 - m, [PINS[i] for i in indices], cutoff)
            laplace = max(laplace, err)
            pins.update({(i, m): value for i, value in zip(indices, values)})
    return bulk.reshape(-1, comb(length, n)), pins, laplace


def measure(matrix, vectors=False):
    if vectors:
        # QR removes redundant rows without forming normal equations.
        # A few N=4 systems need the full right basis of a wide matrix.
        reduced = np.linalg.qr(matrix, mode="r") if matrix.shape[0] > matrix.shape[1] else matrix
        _, singular, vh = svd(reduced, full_matrices=True, lapack_driver="gesvd")
    else:
        singular = np.linalg.svd(matrix, compute_uv=False)
    singular /= singular[0]
    ranks = [int(np.count_nonzero(singular > tol)) for tol in (1e-8, 1e-11)]
    if ranks[0] != ranks[1]:
        raise ArithmeticError("Threshold-dependent rank", ranks)
    rank = ranks[0]
    if not vectors:
        return rank
    dropped = singular[rank] if rank < len(singular) else None
    return rank, singular[rank - 1], dropped, vh[rank:].conj().T


def residual(points, kernel):
    """Largest relative Frobenius residual over individual point blocks."""
    return max(np.linalg.norm(block @ kernel) / np.linalg.norm(block) for block in points)


def check_size(n, length, torus):
    assert comb(length, n) <= 500 and len(GRID) > 4 * length
    q = 3 * length - 5 * n
    cases = list(partitions(q))
    bulk2, pins2, err2 = blocks(n, length, torus, cases, 2)
    bulk4, pins4, err4 = blocks(n, length, torus, cases, 4)
    test, errtest = contact(n, length, torus, 4, HOLDOUT, 4)
    for labels in cases:
        keys = list(enumerate(labels))
        matrix2 = np.vstack([bulk2] + [pins2[key] for key in keys])
        matrix4 = np.vstack([bulk4] + [pins4[key] for key in keys])
        delta = np.linalg.norm(matrix2 - matrix4) / np.linalg.norm(matrix4)
        rank2 = measure(matrix2)
        rank, kept, dropped, kernel = measure(matrix4, vectors=True)
        if rank != rank2:
            raise ArithmeticError("Cutoff-dependent rank", n, length, labels, rank2, rank)
        holdout = residual(test, kernel) if kernel.size else None
        pin = residual([pins4[key] for key in keys], kernel) if keys and kernel.size else None
        if max(delta, holdout or 0, pin or 0) > 1e-10:
            raise ArithmeticError("Large residual", n, length, labels, delta, holdout, pin)
        actual = matrix4.shape[1] - rank
        predicted = prediction(n, length, labels)
        yield dict(torus=torus[0], N=n, L=length, q=q, labels="+".join(map(str, labels)) or "-",
                   rows=matrix4.shape[0], columns=matrix4.shape[1], rank=rank, nullity=actual,
                   predicted=predicted, difference=actual - predicted, min_kept=kept,
                   max_dropped=dropped, cutoff_delta=delta, holdout=holdout, pin_residual=pin,
                   laplace=max(err2, err4, errtest))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--csv", type=Path, help="Save all data, including disagreements.")
    args = parser.parse_args()
    results = []
    for torus in TORI:
        for n, length in SIZES:
            if torus[0] == "C" and (n, length) not in ((6, 10), (5, 9), (4, 9)):
                continue
            results.extend(check_size(n, length, torus))
    if args.csv:
        with args.csv.open("w", encoding="utf-8", newline="") as output:
            writer = csv.DictWriter(output, fieldnames=results[0], lineterminator="\n")
            writer.writeheader()
            for row in results:
                writer.writerow({k: f"{v:.9e}" if isinstance(v, float) else v for k, v in row.items()})
    mismatches = [row for row in results if row["difference"]]
    print(f"{len(results)} systems, {len(mismatches)} disagreements with the extrapolated counts.")
    for row in mismatches:
        print(*(row[key] for key in ("torus", "N", "L", "labels", "nullity", "predicted")))
    for key in ("min_kept", "max_dropped", "cutoff_delta", "holdout", "pin_residual", "laplace"):
        values = [row[key] for row in results if row[key] is not None]
        print(key, (min if key == "min_kept" else max)(values))


if __name__ == "__main__":
    main()
