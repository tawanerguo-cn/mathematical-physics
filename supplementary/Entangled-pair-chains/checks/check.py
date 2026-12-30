"""Exact small-system check of the maximally entangled pair interaction."""

import argparse
import csv
import io
import os
from collections import Counter, defaultdict
from functools import cache
from itertools import product
from math import comb, floor, prod
from pathlib import Path

for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[name] = "1"

import numpy as np
from scipy import sparse as sp
from scipy.sparse.csgraph import connected_components


TABLE = Path(__file__).with_name("spectrum.csv")
DEN = 10**10


def physical_terms(s):
    """Form 2s times the true local projectors, then conjugate by D.

    If an entry is a + sqrt(s)*b, the gauge D_ww = s^(-#ups(w)/2)
    makes it integral. The one-site alphabet is 0,u1,...,us,d1,...,ds.
    """
    d = 2 * s + 1
    eye = np.eye(d * d, dtype=np.int64)
    swaps, cross = np.zeros_like(eye), np.zeros_like(eye)
    for x in range(1, d):
        v = eye[x] - eye[x * d]
        swaps += s * np.outer(v, v)
    diagonal = sum(eye[a * d + s + a] for a in range(1, s + 1))
    for a, b in product(range(1, s + 1), repeat=2):
        if a != b:
            x = a * d + s + b
            cross[x, x] = 2 * s
    # The pair vector before taking its outer product is sqrt(s)|00> - diagonal.
    a0 = s * np.outer(eye[0], eye[0]) + np.outer(diagonal, diagonal)
    a1 = -np.outer(eye[0], diagonal) - np.outer(diagonal, eye[0])
    up = np.array([0] + [1] * s + [0] * s, dtype=np.int64)
    down = np.array([0] + [0] * s + [1] * s, dtype=np.int64)

    def gauge(width, rational, radical=None):
        u = up if width == 1 else np.add.outer(up, up).ravel()
        result = np.zeros_like(rational)
        for power, part in enumerate((rational, radical)):
            if part is None:
                continue
            i, j = np.nonzero(part)
            e = power + u[i] - u[j]
            assert np.all((e >= 0) & (e % 2 == 0))
            result[i, j] += part[i, j] * s ** (e // 2)
        weighted = (s ** (width - u))[:, None] * result
        assert np.array_equal(weighted, weighted.T)
        assert np.array_equal(result @ result, 2 * s * result)
        return sp.csr_matrix(result)

    return {
        "swap": gauge(2, swaps), "pair": gauge(2, a0, a1),
        "cross": gauge(2, cross), "left": gauge(1, 2 * s * np.diag(down)),
        "right": gauge(1, 2 * s * np.diag(up)),
    }


def pair_basis(s):
    """Integer representatives of the s^2 orthogonal arc vectors."""
    basis = {1: [(a, a, 1) for a in range(1, s + 1)]}
    for k in range(1, s):
        basis[k + 1] = [(a, a, 1) for a in range(1, k + 1)] + [(k + 1, k + 1, -k)]
    for a, b in product(range(1, s + 1), repeat=2):
        if a != b:
            basis[len(basis) + 1] = [(a, b, 1)]
    return basis


def arc_coordinates(n, s):
    """Return A and all column labels (reduced sequence, nonnegative path).

    Each shape is matched ignoring color. The two endpoints of an arc
    carry opposite signed copies of one arc label. Orphan labels exceed s^2.
    """
    d, basis = 2 * s + 1, pair_basis(s)
    places = [d ** (n - 1 - j) for j in range(n)]
    rows, values, ptr, labels = [], [], [0], []
    for shape in product((0, 1, -1), repeat=n):
        stack, arcs, orphans = [], [], []
        for i, step in enumerate(shape):
            if step == 1:
                stack.append(i)
            elif step == -1:
                if stack:
                    arcs.append((stack.pop(), i))  # children precede their parents
                else:
                    orphans.append(i)
        orphans.extend(stack)
        for arc_ids in product(basis, repeat=len(arcs)):
            endpoints, retained = list(shape), list(map(bool, shape))
            expansion = [(0, 1)]
            for (i, j), tag in zip(arcs, arc_ids):
                endpoints[i], endpoints[j] = tag, -tag
                if tag == 1 and not any(retained[i + 1:j]):
                    retained[i] = retained[j] = False
                expansion = [
                    (row + a * places[i] + (s + b) * places[j], v * coeff)
                    for row, v in expansion for a, b, coeff in basis[tag]
                ]
            path = tuple(1 if retained[i] else step for i, step in enumerate(shape))
            for colors in product(range(1, s + 1), repeat=len(orphans)):
                offset = 0
                for i, a in zip(orphans, colors):
                    endpoints[i] = shape[i] * (s * s + a)
                    offset += (a if shape[i] == 1 else s + a) * places[i]
                r = tuple(x for i, x in enumerate(endpoints) if retained[i])
                labels.append((r, path))
                for row, v in expansion:
                    rows.append(row + offset)
                    values.append(v)
                ptr.append(len(rows))

    assert len(labels) == d**n == len(set(labels))
    a = sp.csc_matrix((np.array(values, dtype=np.int64), rows, ptr), shape=(d**n, d**n))
    # W = s^n D^2. The norm of D times a column depends only on r.
    w = np.array([1], dtype=np.int64)
    for _ in range(n):
        w = np.kron(w, [s] + [1] * s + [s] * s)
    norm2 = {k: sum(v**2 for _, _, v in terms) for k, terms in basis.items()}
    diag = [s ** (n - sum(t > 0 for t in r)) * prod(norm2.get(t, 1) for t in r)
            for r, _ in labels]
    gram = a.T @ sp.diags(w, dtype=np.int64) @ a
    assert (gram - sp.diags(diag, dtype=np.int64)).nnz == 0
    return a, labels


@cache
def path_data(path):
    """Independently find the last upcrossing of each level and all empty slots.

    Empty slot j is recorded as bit j at its physical location, indexed
    0 (left end), 1,...,n-1 (bonds), n (right end).
    """
    height, last = 0, {}
    for i, step in enumerate(path):
        if step == 1:
            last[height] = i
        height += step
        if height < 0:
            return None
    cuts = [-1] + [last[j] for j in range(height)] + [len(path)]
    hits = [0] * (len(path) + 1)
    for j, (a, b) in enumerate(zip(cuts, cuts[1:])):
        if a + 1 == b:
            hits[b] = 1 << j
    return height, tuple(hits)


@cache
def paths(n):
    result = defaultdict(list)
    for path in product((0, 1, -1), repeat=n):
        data = path_data(path)
        if data is not None:
            result[data[0]].append(path)
    return result


def penalty_masks(r, s):
    if not r:
        return 0, 0
    ends = int(r[0] < 0) + (int(r[-1] > 0) << len(r))
    peaks = sum(1 << j for j in range(1, len(r))
                if s < r[j - 1] <= s * s and r[j] == -r[j - 1])
    return ends, peaks


@cache
def move(path, i):
    x, y = path[i:i + 2]
    if (x == 0) != (y == 0):
        kind, pair = "swap", (y, x)
    elif (x, y) in ((0, 0), (1, -1)):
        kind, pair = "pair", ((1, -1) if x == 0 else (0, 0))
    else:
        return None
    return kind, path[:i] + pair + path[i + 2:]


def check_terms(n, s, a, labels):
    """Check each conjugated tensor term K A = s A B, with B in units of 2H."""
    d, dim = 2 * s + 1, len(labels)
    index = {label: i for i, label in enumerate(labels)}
    counts = Counter(r for r, _ in labels)
    masks = {r: penalty_masks(r, s) for r in counts}
    for r, count in counts.items():
        assert count == len(paths(n)[len(r)])
    for r, p in labels:
        assert path_data(p)[0] == len(r)
    for kind, local in physical_terms(s).items():
        sites = {"left": [0], "right": [n]}.get(kind, range(1, n))
        for site in sites:
            start, stop = max(0, site - 1), min(n, site + 1)
            before = sp.eye(d**start, dtype=np.int64, format="csr")
            after = sp.eye(d**(n - stop), dtype=np.int64, format="csr")
            k = sp.kron(sp.kron(before, local, format="csr"), after, format="csr")
            if kind in ("swap", "pair"):
                src, dst = [], []
                for i, (r, p) in enumerate(labels):
                    event = move(p, site - 1)
                    if event is not None and event[0] == kind:
                        src.append(i)
                        dst.append(index[r, event[1]])
                data = [1] * len(src) + [-1] * len(dst)
                b = sp.csr_matrix((data, (src + dst, src + src)), (dim, dim), dtype=np.int64)
            else:
                component = 1 if kind == "cross" else 0
                diag = [2 * int(bool(masks[r][component] & path_data(p)[1][site]))
                        for r, p in labels]
                b = sp.diags(diag, dtype=np.int64, format="csr")
            assert (k @ a - s * (a @ b)).nnz == 0, (s, n, kind, site)
    return masks


@cache
def graph(n, m):
    ps = paths(n)[m]
    index = {p: j for j, p in enumerate(ps)}
    lap = np.zeros((len(ps), len(ps)), dtype=np.int64)
    for j, p in enumerate(ps):
        for i in range(n - 1):
            event = move(p, i)
            if event is not None:
                lap[j, j] += 1
                lap[j, index[event[1]]] -= 1
    assert np.array_equal(lap, lap.T) and not np.any(lap.sum(axis=1))
    assert connected_components(sp.csr_matrix(lap), directed=False)[0] == 1
    if m == 1:
        # Reflect both ordinary slots, leaving the sole unmatched up step up.
        reflection = []
        for p in ps:
            last = max(i for i in range(n) if sum(p[:i]) == 0 and p[i] == 1)
            rev = tuple(x if i == last else -x for i, x in reversed(list(enumerate(p))))
            assert path_data(p)[1][0] == path_data(rev)[1][-1] // 2
            reflection.append(index[rev])
        assert sorted(reflection) == list(range(len(ps)))
        assert np.array_equal(lap[np.ix_(reflection, reflection)], lap)
    return lap


@cache
def lifted(n, m, mask):
    # Eliminate the known zero eigenvalue in a connected, unpenalized block
    # by adding 2J to 2H. Its replacement has energy equal to the block size.
    lap = graph(n, m)
    if not mask:
        return lap + 2
    v = [(mask & sum(path_data(p)[1])).bit_count() for p in paths(n)[m]]
    assert max(v) > 0
    return lap + 2 * np.diag(v)


@cache
def below(n, m, mask, numerator):
    """Inertia of DEN * (2H lifted) - 2 * numerator * I, by Bareiss elimination."""
    matrix = (DEN * lifted(n, m, mask)).tolist()
    size = len(matrix)
    for i in range(size):
        matrix[i][i] -= 2 * numerator
    previous, negative = 1, 0
    for k in range(size):
        pivot = matrix[k][k]
        assert pivot != 0, "Threshold hits a leading principal minor"
        negative += (pivot < 0) != (previous < 0)
        for i in range(k + 1, size):
            row = matrix[i]
            for j in range(k + 1, i + 1):
                row[j], remainder = divmod(pivot * row[j] - row[k] * matrix[j][k], previous)
                assert remainder == 0
        previous = pivot
    return negative


def ground_count(s, m, cross):
    # First sign up and last down, with r peaks, hence 2r-1 changes.
    choices = s - 1 if cross else s * s - 1
    return 1 if m == 0 else sum(comb(m - 1, 2 * r - 1) * s ** (m - 2 * r) * choices**r
                                for r in range(1, m // 2 + 1))


def summarize(n, s, masks, cross):
    classes = Counter((len(r), ends | (peaks if cross else 0))
                      for r, (ends, peaks) in masks.items())
    for m in range(n + 1):
        assert classes[m, 0] == ground_count(s, m, cross)
    nullity = sum(classes[m, 0] for m in range(n + 1))
    # Floating point only proposes two cuts. Both are certified with integers.
    estimate = min(np.linalg.eigvalsh(lifted(n, m, mask))[0] / 2 for m, mask in classes)
    lo = floor(estimate * DEN)
    hi = lo + 1
    assert 0 < lo < hi < DEN
    winners = []
    for (m, mask), copies in sorted(classes.items()):
        assert below(n, m, mask, lo) == 0
        count = below(n, m, mask, hi)
        if count:
            winners.append((m, mask, count * copies))
    assert winners == [(1, 1, s), (1, 2, s)]
    return dict(N=n, s=s, cross=int(cross), dimension=(2 * s + 1)**n, blocks=len(masks),
                nullity=nullity, gap_lower=f"0.{lo:010d}", gap_upper=f"0.{hi:010d}",
                levels_in_interval=sum(x[2] for x in winners),
                sectors="|".join(f"{m}/{mask}/{k}" for m, mask, k in winners))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="replace spectrum.csv after passing")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    rows = []
    for s, max_length in [(1, 6), (2, 6), (3, 5)]:
        for n in range(2, max_length + 1):
            a, labels = arc_coordinates(n, s)
            masks = check_terms(n, s, a, labels)
            for cross in (0, 1):
                rows.append(summarize(n, s, masks, cross))
    stream = io.StringIO()
    writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    if args.write:
        TABLE.write_text(stream.getvalue(), encoding="utf-8", newline="")
    assert TABLE.read_text(encoding="utf-8") == stream.getvalue()
    print(f"OK: {len(rows)} cases, full tensor identities, zero counts and gap intervals.")


if __name__ == "__main__":
    main()
