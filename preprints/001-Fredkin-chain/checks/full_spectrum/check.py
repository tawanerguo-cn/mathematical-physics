"""Full tensor-product Fredkin check. See README.md for the normalization."""

import argparse
import csv
import os

for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"

from fractions import Fraction
from itertools import product
from math import comb
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.sparse import csgraph
from scipy.sparse.linalg import eigsh, splu


def hamiltonian(n, s, t):
    """Return the integer matrix (p^2+q^2) H on all (2s)^(2n) words, t=p/q."""
    p, q = t.numerator, t.denominator
    den = p*p + q*q
    d, length = 2*s, 2*n
    colors = range(s)  # u_c -> c, d_c -> c+s
    triple = np.zeros((d**3, d**3), dtype=np.int64)
    pair = np.zeros((d*d, d*d), dtype=np.int64)

    def add_move(high, low):
        a, b = (np.ravel_multi_index(word, (d, d, d)) for word in (high, low))
        triple[a, a] += q*q
        triple[b, b] += p*p
        triple[a, b] -= p*q
        triple[b, a] -= p*q

    for a, b, c in product(colors, repeat=3):
        add_move((a, b, c+s), (b, c+s, a))
        add_move((a, b+s, c+s), (c+s, a, b+s))
    for a, b in product(colors, repeat=2):
        if a != b:
            mismatch = a*d + b+s
            pair[mismatch, mismatch] += 1
        if a < b:  # 1/2 of the ordered sum
            i, j = a*d + a+s, b*d + b+s
            pair[i, i] += 1
            pair[j, j] += 1
            pair[i, j] -= 1
            pair[j, i] -= 1

    def embed(local, start, width):
        lhs = sparse.eye(d**start, dtype=np.int64, format="csr")
        rhs = sparse.eye(d**(length-start-width), dtype=np.int64, format="csr")
        return sparse.kron(lhs, sparse.kron(local, rhs, format="csr"), format="csr")

    left = np.diag([0]*s + [den]*s)
    right = np.diag([den]*s + [0]*s)
    matrix = embed(left, 0, 1) + embed(right, length-1, 1)
    if pair.any():
        for j in range(length-1):
            matrix += embed(den * pair, j, 2)
    for j in range(length-2):
        matrix += embed(triple, j, 3)
    matrix.eliminate_zeros()
    assert matrix.dtype == np.int64 and (matrix - matrix.T).nnz == 0
    assert matrix.shape == (d**length, d**length)
    # Independent normalization check: traces for both boundaries, triples, pairs.
    trace = (1 + Fraction(length-2, 4) + Fraction((length-1)*(s-1), 2*s))
    assert int(matrix.diagonal().sum()) == den * d**length * trace
    off = matrix - sparse.diags(matrix.diagonal(), dtype=np.int64)
    assert not np.any(off.data > 0)
    return matrix, den


def sectors(n, s, matrix):
    """Label every basis vector *after* constructing H, ignoring color during pairing."""
    size = matrix.shape[0]
    rows = np.arange(size)
    stack = np.zeros((size, 2*n+1), np.int32)
    shape = np.zeros(size, dtype=np.int64)
    p, q, k, area = np.zeros((4, size), dtype=np.int32)
    for j in reversed(range(2*n)):
        step = rows // ((2*s)**j) % (2*s)
        up = step < s
        shape = 2*shape + (~up)
        pop = (~up) & (q != 0)
        k += pop & (stack[rows, q] != step-s)
        p += (~up) & (~pop)
        q += up.astype(np.int32) - pop
        stack[up, q[up]] = step[up]
        area += q-p
    count, component = csgraph.connected_components(matrix, directed=False)
    labels = np.column_stack((p, q, k))
    representative = np.empty(count, dtype=np.int64)
    representative[component] = rows
    assert np.array_equal(labels[representative[component]], labels)
    groups = {}
    for label in np.unique(labels, axis=0):
        indices = np.flatnonzero(np.all(labels == label, axis=1))
        groups[tuple(map(int, label))] = indices
    ground = groups[(0, 0, 0)]
    assert len(ground) == comb(2*n, n)//(n+1) * s**n
    assert len(np.unique(component[ground])) == 1
    return groups, area, component, shape


def int_mv(a, x):
    """Exact Python-integer CSR matrix-vector product for a matrix without empty rows."""
    assert np.all(np.diff(a.indptr) > 0) and x.dtype == object
    return np.add.reduceat(a.data.astype(object) * x[a.indices], a.indptr[:-1])


def nearest_int(x):
    return np.array([round(float(v)) for v in x], dtype=object)


def winner_quotient(n, s, h, groups, component, shape):
    """Check the proposed quotient on *every* row of the candidate subspace."""
    a, b = groups[2, 0, 0], groups[0, 2, 0]
    ids = np.r_[a, b]
    reverse_complement = np.zeros(len(b), dtype=np.int64)
    for j in range(2*n):
        reverse_complement = 2*reverse_complement + (1 - ((shape[b] >> j) & 1))
    codes = np.r_[shape[a], reverse_complement]
    _, first, inverse = np.unique(codes, return_index=True, return_inverse=True)
    size = len(first)
    labels = np.unique(component[ids])
    assert len(labels) == 2*s*s
    for label in labels:
        cover = np.bincount(inverse[component[ids] == label], minlength=size)
        assert np.all(cover == s**(n-1))
    lift = sparse.csr_matrix((np.ones(len(ids), dtype=np.int64),
                              (np.arange(len(ids)), inverse)), shape=(len(ids), size))
    image = h[ids][:, ids] @ lift
    quotient = image[first]
    assert (image - lift @ quotient).nnz == 0
    assert (quotient - quotient.T).nnz == 0
    assert csgraph.connected_components(quotient, directed=False)[0] == 1
    return quotient, ids


PRECISION = 10**30


def gap_interval(h, den):
    """Integer Collatz bounds. Floating-point solves only propose a test vector."""
    lu = splu(h.astype(float).tocsc())
    v = np.full(h.shape[0], 10**60, dtype=object)
    for _ in range(65):
        y = np.zeros(len(v), dtype=object)
        for __ in range(10):
            r = v - int_mv(h, y)
            y += nearest_int(lu.solve(r.astype(float)))
            if max(abs(r))*10**38 < max(v):
                break
        assert min(y) > 0
        v = (y * 10**60) // max(y)
        assert min(v) > 0
        w = int_mv(h, v)
        low = min((PRECISION*w) // (den*v))
        high = max(-((-PRECISION*w) // (den*v)))
        if low > 0 and (high-low)*10**14 < low:
            # Round the interval outwards for a portable CSV certificate.
            unit = 10**max(0, len(str(low))-14)
            low = low//unit * unit
            high = -((-high)//unit) * unit
            assert low > 0 and (high-low)*10**12 < low
            assert np.all(low*den*v <= PRECISION*w)
            assert np.all(high*den*v >= PRECISION*w)
            return int(low), int(high)
    raise ArithmeticError("Insufficient accuracy for a certified interval")


def above(h, den, upper):
    """A positive vector with positive shifted image certifies a strict lower bound."""
    shifted = h.astype(float) - (den * upper/PRECISION) * sparse.eye(h.shape[0])
    z = nearest_int(splu(shifted.tocsc()).solve(np.ones(h.shape[0])) * 1e18)
    return min(z) > 0 and min(PRECISION*int_mv(h, z) - den*upper*z) > 0


def check_ground(h, den, upper, n, t, area):
    degree = (n*n-n)//2
    exponents = (area-n)//2
    assert np.all(area == 2*exponents+n)
    assert np.all((0 <= exponents) & (exponents <= degree))
    g = np.array([t.numerator**int(m) * t.denominator**(degree-int(m))
                  for m in exponents], dtype=object)
    assert min(g) > 0 and np.all(int_mv(h, g) == 0)
    keep = np.arange(len(g)) != np.argmax(g)
    if above(h[keep][:, keep], den, upper):
        return "interlace"
    # If the minor bound is too weak, lift the known kernel by one energy unit.
    # Use the inverse Cholesky factor as a proposal, then certify by integer congruence.
    norm = g @ g
    a = h.toarray().astype(object) * (norm*PRECISION)
    a += np.outer(g, g) * (den*PRECISION)
    a[np.diag_indices(len(g))] -= den*upper*norm
    scaled = a.astype(float) / float(norm*PRECISION)
    r = nearest_int(np.linalg.inv(np.linalg.cholesky(scaled)).ravel()*1e12).reshape(a.shape)
    test = (r @ a) @ r.T
    assert np.all(2*np.diag(test) > np.sum(np.abs(test), axis=1))
    return "congruence"


def approximate(h, den, j):
    """Diagnostic floating-point eigenvalue; never used in the proof of ordering."""
    a = h.astype(float)/den
    if a.shape[0] < 65:
        values, vectors = np.linalg.eigh(a.toarray())
    else:
        values, vectors = eigsh(a, k=j+1, sigma=-1e-8, which="LM",
                                v0=np.random.default_rng(42).normal(size=a.shape[0]))
    value, vector = values[j], vectors[:, j]
    assert np.linalg.norm(a @ vector - value*vector) < 1e-9
    return f"{value:.8g}"


def check(n, s, t, single_color):
    h, den = hamiltonian(n, s, t)
    groups, area, comp, shape = sectors(n, s, h)
    quotient, winners = winner_quotient(n, s, h, groups, comp, shape)
    if s == 1:
        single_color[n] = quotient
    else:
        assert (single_color[n] - quotient).nnz == 0
    low, high = gap_interval(quotient, den)
    dyck = groups[0, 0, 0]
    clean = h[dyck][:, dyck]
    method = check_ground(clean, den, high, n, t, area[dyck])
    other = np.ones(h.shape[0], dtype=bool)
    other[np.r_[dyck, winners]] = False
    assert above(h[other][:, other], den, high)
    mismatch_min = ""
    if s > 1:
        mismatch = np.concatenate([ids for (_, _, k), ids in groups.items() if k])
        mismatch_min = approximate(h[mismatch][:, mismatch], den, 0)
    exponent = (n+1)**2//2-2
    value = (low+high)/(2*PRECISION)
    return dict(s=s, n=n, t=str(t), dimension=len(comp), blocks=len(np.unique(comp)),
                gap_multiplicity=2*s*s, lower_times_1e30=low, upper_times_1e30=high,
                gap=f"{value:.12g}", B=exponent, gap_times_t_to_B=f"{value*float(t)**exponent:.10g}",
                dyck_check=method, dyck_gap_float=approximate(clean, den, 1),
                mismatch_min_float=mismatch_min)


def main():
    if not __debug__:
        raise RuntimeError("Checks require assertions. Do not use python -O.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="Regenerate spectrum.csv after all checks pass")
    args = parser.parse_args()
    results = []
    for t in (Fraction(3, 2), Fraction(2), Fraction(3)):
        single_color = {}
        for s in (1, 2):
            for n in range(2, 8 if s == 1 else 5):
                result = check(n, s, t, single_color)
                results.append(result)
                print(t, s, n, result["gap"], result["gap_times_t_to_B"], flush=True)
    path = Path(__file__).with_name("spectrum.csv")
    if args.write:
        with path.open("w", encoding="utf-8", newline="") as out:
            writer = csv.DictWriter(out, fieldnames=list(results[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(results)
    else:
        with path.open(encoding="utf-8", newline="") as saved:
            rows = list(csv.DictReader(saved))
        assert len(rows) == len(results)
        for result, row in zip(results, rows):
            for key, value in result.items():
                if key.endswith("_float") and value:
                    assert np.isclose(float(value), float(row[key]), rtol=2e-7, atol=0)
                else:
                    assert str(value) == row[key], (key, result, row)
    print(f"OK: {len(results)} full-space checks")


if __name__ == "__main__":
    main()
