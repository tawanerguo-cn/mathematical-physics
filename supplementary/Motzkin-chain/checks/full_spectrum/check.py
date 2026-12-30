"""Full-space, integer-certified low-energy checks for the deformed Motzkin chain."""

import argparse
import csv
import os
from fractions import Fraction
from math import comb
from pathlib import Path

for variable in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[variable] = "1"

import numpy as np
from scipy import sparse
from scipy.sparse import csgraph
from scipy.sparse.linalg import splu


def build(n, s, t):
    """Form M = (p² + q²) H on all words, with 0, 1..s (up), s+1..2s (down)."""
    p, q = t.numerator, t.denominator
    den = p*p + q*q
    d = 2*s + 1
    rows = np.arange(d**n, dtype=np.int64)
    place = d ** np.arange(n-1, -1, -1, dtype=np.int64)
    words = (rows[:, None] // place) % d
    boundary = (words[:, 0] > s).astype(np.int64) + ((0 < words[:, -1]) & (words[:, -1] <= s))
    diagonal = den * boundary
    source, dest = [], []

    for j in range(n-1):
        first, second = words[:, j], words[:, j+1]
        cross = (0 < first) & (first <= s) & (second > s) & (first != second-s)
        diagonal[cross] += den

        def move(a, b, c, e):
            """Add the outer product of q|ab> - p|ce>, in every environment."""
            high = rows[(first == a) & (second == b)]
            low = high + (c-a)*place[j] + (e-b)*place[j+1]
            diagonal[high] += q*q
            diagonal[low] += p*p
            source.append(high)
            dest.append(low)

        for color in range(1, s+1):
            move(color, 0, 0, color)
            move(0, color+s, color+s, 0)
            move(color, color+s, 0, 0)

    source, dest = np.concatenate(source), np.concatenate(dest)
    upper = sparse.csr_matrix((np.full(len(source), -p*q, dtype=np.int64),
                               (source, dest)), shape=(len(rows), len(rows)))
    matrix = upper + upper.T + sparse.diags(diagonal, format="csr", dtype=np.int64)
    trace = 2*s*d**(n-1) + (n-1)*(3*s + s*(s-1))*d**(n-2)
    assert int(matrix.diagonal().sum()) == den*trace
    assert (matrix-matrix.T).nnz == 0
    off = matrix - sparse.diags(matrix.diagonal(), dtype=np.int64)
    assert np.all(off.data == -p*q)
    return matrix, den, words, boundary


def check_tensor(matrix, n, s, t):
    """Independent Kronecker construction on at most 625 words."""
    p, q = t.numerator, t.denominator
    d, den = 2*s+1, p*p+q*q
    eye = lambda k: np.eye(d**k, dtype=np.int64)
    pair = eye(2).reshape(d, d, d*d)
    local = np.zeros((d*d, d*d), dtype=np.int64)
    for i in range(1, s+1):
        for v in (q*pair[i, 0]-p*pair[0, i], q*pair[0, s+i]-p*pair[s+i, 0],
                  q*pair[i, s+i]-p*pair[0, 0]):
            local += np.outer(v, v)
        for j in range(1, s+1):
            if j != i:
                v = pair[i, s+j]
                local += den*np.outer(v, v)
    full = np.kron(np.diag([0]*(s+1)+[den]*s), eye(n-1))
    full += np.kron(eye(n-1), np.diag([0]+[den]*s+[0]*s))
    for j in range(n-1):
        full += np.kron(eye(j), np.kron(local, eye(n-j-2)))
    assert np.array_equal(full, matrix.toarray())


def classify(words, s, matrix):
    """Count unmatched downs, unmatched ups and mismatched pairs by a color-blind stack."""
    size, n = words.shape
    rows = np.arange(size)
    stack = np.zeros((size, n+1), dtype=np.int64)
    down, up, mismatch, area, down_color = np.zeros((5, size), dtype=np.int64)
    for letter in words.T:
        push = (0 < letter) & (letter <= s)
        pop = (letter > s) & (up > 0)
        mismatch += pop & (stack[rows, up] != letter-s)
        unmatched = (letter > s) & ~pop
        down_color[unmatched] = letter[unmatched]-s
        down += unmatched
        up += push.astype(np.int64) - pop
        stack[push, up[push]] = letter[push]
        area += up-down
    count, component = csgraph.connected_components(matrix, directed=False)
    first = np.empty(count, dtype=np.int64)
    first[component] = rows
    for label in (down, up, mismatch):
        assert np.array_equal(label, label[first[component]])
    clean = rows[(up+down+mismatch) == 0]
    expected = sum(comb(n, 2*j) * comb(2*j, j)//(j+1) * s**j for j in range(n//2+1))
    assert len(clean) == expected and len(np.unique(component[clean])) == 1
    single = rows[(up+down == 1) & (mismatch == 0)]
    assert len(np.unique(component[single])) == 2*s
    color = np.where(down > 0, -down_color, stack[:, 1])
    assert len(np.unique(color[single])) == 2*s
    assert np.array_equal(color[single], color[first[component[single]]])
    return clean, single, area, component, mismatch


def block(matrix, selected):
    return matrix[selected][:, selected].tocsr()


def single_quotient(matrix, words, single, component, s):
    """Check the shape reduction on every row, with the correct color multiplicities."""
    steps = words[single]
    signs = np.sign(steps) - 2*(steps > s)
    flip = signs.sum(axis=1) > 0
    signs[flip] = -signs[flip, ::-1]  # orient all words with unmatched down-step
    assert np.all(signs.sum(axis=1) == -1)
    shapes, first, inverse = np.unique(signs, axis=0, return_index=True, return_inverse=True)
    inverse = inverse.reshape(-1)
    multiplicity = s ** np.sum(shapes == 1, axis=1)
    for label in np.unique(component[single]):
        cover = np.bincount(inverse[component[single] == label], minlength=len(shapes))
        assert np.array_equal(cover, multiplicity)
    lift = sparse.csr_matrix((np.ones(len(single), dtype=np.int64),
                              (np.arange(len(single)), inverse)), shape=(len(single), len(shapes)))
    image = block(matrix, single) @ lift
    quotient = image[first]
    assert (image - lift @ quotient).nnz == 0
    weighted = sparse.diags(multiplicity, dtype=np.int64) @ quotient
    assert (weighted - weighted.T).nnz == 0
    assert csgraph.connected_components(quotient, directed=False)[0] == 1
    return quotient


SCALE = 10**30


def product_exact(matrix, vector):
    """Python integers in both factors and in the row reductions."""
    assert vector.dtype == object and np.all(np.diff(matrix.indptr) > 0)
    return np.add.reduceat(matrix.data.astype(object) * vector[matrix.indices], matrix.indptr[:-1])


def rounded(values):
    return np.array([round(float(v)) for v in values], dtype=object)


def enclose(quotient, den):
    """Inverse iteration proposes v. Only final integer comparisons certify the interval."""
    lu = splu(quotient.astype(float).tocsc())
    v = np.full(quotient.shape[0], 10**60, dtype=object)
    for _ in range(80):
        y = np.zeros(len(v), dtype=object)
        for _ in range(12):
            residual = v - product_exact(quotient, y)
            if max(abs(residual))*10**40 < max(v):
                break
            y += rounded(lu.solve(residual.astype(float)))
        assert min(y) > 0
        v = y * 10**60 // max(y)
        assert min(v) > 0
        w = product_exact(quotient, v)
        low = int(min((SCALE*w) // (den*v)))
        high = int(max(-((-SCALE*w) // (den*v))))
        if low > 0 and (high-low)*10**15 < low:
            # Outward rounding makes the recorded endpoints portable.
            unit = 10**max(0, len(str(low))-14)
            low = low//unit * unit
            high = -((-high)//unit) * unit
            assert low > 0 and (high-low)*10**12 < low
            assert np.all(den*low*v <= SCALE*w)
            assert np.all(den*high*v >= SCALE*w)
            return low, high
    raise ArithmeticError("No sufficiently narrow certificate found")


def above(matrix, den, upper):
    """Test (M - D U I)z > 0 with z > 0. Also works for disconnected subspaces."""
    size = matrix.shape[0]
    if size == 0:
        return True
    shifted = matrix.astype(float) - (den*upper/SCALE)*sparse.eye(size)
    z = rounded(splu(shifted.tocsc()).solve(np.ones(size))*1e18)
    return min(z) > 0 and min(SCALE*product_exact(matrix, z) - den*upper*z) > 0


def test_ground(matrix, den, upper, area, n, s, t, mode):
    """Verify the exact ground state and count competing eigenvalues in its block."""
    degree = n*n//4
    p, q = t.numerator, t.denominator
    assert min(area) == 0 and max(area) == degree
    g = np.array([p**int(a) * q**(degree-int(a)) for a in area], dtype=object)
    assert min(g) > 0 and np.all(product_exact(matrix, g) == 0)
    if n == 2:
        # Ordered as 00, u1d1, ..., usds. The nonzero eigenvalues are q² (s-1
        # times) and q²+s p². At a hard boundary the former ties the single defect.
        expected = q*q*np.eye(s+1, dtype=np.int64)
        expected[0, 0] = s*p*p
        expected[0, 1:] = expected[1:, 0] = -p*q
        assert np.array_equal(matrix.toarray(), expected)
        assert (q*q+s*p*p)*SCALE > den*upper
        if mode == "hard":
            return "two_sites", s-1
        assert q*q*SCALE > den*upper
        return "two_sites", 0
    minor = block(matrix, np.arange(len(g)) != np.argmax(g))
    if above(minor, den, upper):
        return "interlace", 0

    # Lift the kernel to energy 1, subtract U, and clear all denominators.
    # The integer congruence must be strictly diagonally dominant with positive diagonal.
    assert len(g) <= 250
    norm = g @ g
    a = matrix.toarray().astype(object) * (norm*SCALE)
    a += np.outer(g, g)*(den*SCALE)
    a[np.diag_indices(len(g))] -= den*upper*norm
    factor = np.linalg.cholesky(a.astype(float)/float(norm*SCALE))
    r = rounded(np.linalg.inv(factor).ravel()*1e12).reshape(a.shape)
    test = (r @ a) @ r.T
    assert np.all(2*np.diag(test) > np.sum(np.abs(test), axis=1))
    return "congruence", 0


def check(n, s, t):
    matrix, den, words, boundary = build(n, s, t)
    if n <= 4:
        check_tensor(matrix, n, s, t)
    results = []
    for mode in ("soft", "hard"):
        keep = boundary >= 0 if mode == "soft" else boundary == 0
        h = block(matrix, keep)
        size = h.shape[0]
        assert size == ((2*s+1)**n if mode == "soft" else (s+1)**2*(2*s+1)**(n-2))
        clean, single, area, component, mismatch = classify(words[keep], s, h)
        quotient = single_quotient(h, words[keep], single, component, s)
        low, high = enclose(quotient, den)
        if n == 2 and mode == "hard":
            assert np.array_equal(quotient.toarray(), [[t.denominator**2]])
        method, extra = test_ground(block(h, clean), den, high, area[clean], n, s, t, mode)
        rest = np.ones(size, dtype=bool)
        rest[np.r_[clean, single]] = False
        assert np.all(rest[mismatch > 0])
        assert above(block(h, rest), den, high)
        exponent = Fraction(n*n, 4) + n
        gap = (low+high)/(2*SCALE)
        results.append(dict(t=str(t), s=s, N=n, boundary=mode, dimension=size,
                            components=int(component.max())+1, ground_block=len(clean),
                            mismatch_states=int(np.count_nonzero(mismatch)),
                            single_block=len(single)//(2*s), shapes=quotient.shape[0],
                            ground_check=method, single_multiplicity=2*s,
                            paired_multiplicity=extra, gap_multiplicity=2*s+extra,
                            lower_times_1e30=low, upper_times_1e30=high,
                            gap=f"{gap:.12g}", B=str(exponent),
                            gap_times_t_to_B=f"{gap*float(t)**float(exponent):.10g}"))
    assert results[0]["upper_times_1e30"] < results[1]["lower_times_1e30"]
    return results


def main():
    if not __debug__:
        raise RuntimeError("Run without -O. Assertions are required.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="Write spectrum.csv after all checks pass")
    args = parser.parse_args()
    results = []
    for t in (Fraction(11, 10), Fraction(3, 2), Fraction(2), Fraction(3)):
        for s, end in ((1, 8), (2, 6)):
            for n in range(2, end+1):
                pair = check(n, s, t)
                results.extend(pair)
                print(t, s, n, *(r["gap"] for r in pair), flush=True)
    path = Path(__file__).with_name("spectrum.csv")
    if args.write:
        with path.open("w", encoding="utf-8", newline="") as out:
            writer = csv.DictWriter(out, fieldnames=list(results[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(results)
    else:
        with path.open(encoding="utf-8", newline="") as saved:
            rows = list(csv.DictReader(saved))
        assert len(results) == len(rows)
        for row, found in zip(rows, results):
            assert row == {k: str(v) for k, v in found.items()}, (row, found)
    print(f"OK: {len(results)} full-space checks")


if __name__ == "__main__":
    main()
