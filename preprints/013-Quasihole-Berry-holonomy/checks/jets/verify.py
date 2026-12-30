"""Enclose the curvature jets of the physical zero-mode bundle.

Read only index choices from choices.json. All matrix entries, including the
three-body Fourier rows, are rebuilt with rigorous enclosures. No BLAS needed.
"""
from itertools import combinations
from math import comb, factorial
from pathlib import Path
import json

from flint import acb, acb_mat, arb, ctx

CUTOFF = 32
BITS = 400
ERROR = acb(arb(0, (1, -850)), arb(0, (1, -850)))
ROOT = Path(__file__).resolve().parent


def coefficients(L, m):
    # n = 0 mod L labels the first orbital, zero boundary twists.
    ns = [range(-CUTOFF + (j+CUTOFF) % L, CUTOFF+1, L) for j in range(L)]
    q = {i: arb((1, -i*i)) for i in range(-CUTOFF, CUTOFF+1)}
    triples = {}
    for s in range(-(3*L//2), 3*L//2+1):
        row = {}
        for a, b, c in combinations(range(L), 3):
            if (a+b+c-s) % L != 0:
                continue
            value = arb(0)
            for i in ns[a]:
                for j in ns[b]:
                    k = s-i-j
                    if abs(k) <= CUTOFF:
                        value += q[i]*q[j]*q[k]*((j-i)*(k-i)*(k-j))
            row[a,b,c] = acb(value)+ERROR
        triples[s] = row

    def pairs(t, order):
        # e^u times t is the moving multiplicative coordinate.
        vals = {i: t**i*q[i] for i in q}
        out = [{} for _ in range(order+1)]
        for a, b in combinations(range(L), 2):
            val = [acb(0) for _ in out]
            for i in ns[a]:
                for j in ns[b]:
                    term = vals[i]*vals[j]*(j-i)
                    for h in range(order+1):
                        val[h] += term
                        term *= i+j
            for h, v in enumerate(val):
                out[h][a,b] = v/factorial(h)+ERROR
        return out
    return triples, pairs(acb(2, 1), 0), pairs(acb(-3, 2)/8, m+1)

def build(n):
    if n not in (3, 4):
        raise ValueError("Use N=3 or 4")
    m = 5-n
    L = 2*n+1
    basis = list(combinations(range(L), n))
    cols = {s: i for i, s in enumerate(basis)}
    triples, fixed, moving = coefficients(L, m)
    blocks = [[] for _ in range(m+2)]

    def add(k, jets):
        for spec in combinations(range(L), n-k):
            rows = [{} for _ in blocks]
            for active in combinations([a for a in range(L) if a not in spec], k):
                j = cols[tuple(sorted(active+spec))]
                sign = (-1)**sum(a > b for a in active for b in spec)
                for row, vals in zip(rows, jets):
                    if active in vals:
                        row[j] = sign*vals[active]
            for block, row in zip(blocks, rows):
                block.append(row)

    for triple in triples.values():
        add(3, [triple])
    add(2, fixed)
    add(2, moving)
    return blocks


def rectangle(rows, ri, ci):
    return acb_mat(len(ri), len(ci),
                   [rows[i].get(j, 0) for i in ri for j in ci])


def require(condition, msg):
    if not condition:
        raise ArithmeticError(msg)


def inverse(A):
    B = A.inv()
    # Certify with a fixed approximate inverse as well. If ||I-BA||<1, A is nonsingular.
    defect = B.mid()*A
    for i in range(A.nrows()):
        require(sum(abs(defect[i, j]-int(i == j)) for j in range(A.ncols())) < 1,
                "preconditioned inverse test failed")
    return B


def star(A):
    return A.conjugate().transpose()


def generators(n, blocks, ri, ci):
    dim = comb(2*n+1, n)
    k = dim-8
    require(len(ri) == len(ci) == len(set(ri)) == len(set(ci)) == k and
            set(ri) <= set(range(len(blocks[0]))) and set(ci) <= set(range(dim)),
            "invalid row or column choice")
    # Put pivot coordinates first. This common reordering preserves the physical metric.
    free = sorted(set(range(dim))-set(ci))
    mats = [rectangle(b,ri,ci+free) for b in blocks]
    inv = inverse(rectangle(blocks[0],ri,ci))
    Y = []
    for h in range(len(blocks)):
        if h == 0:
            rhs = rectangle(blocks[0],ri,free)
        else:
            rhs = sum((mats[j]*Y[h-j] for j in range(1,h+1)), acb_mat(k,8))
        top = (-inv*rhs).tolist()
        bottom = [[int(i == j and h == 0) for i in range(8)] for j in range(8)]
        Y.append(acb_mat(top+bottom))

    invG = inverse(star(Y[0])*Y[0])
    # Y(u)=J(u)R(u), R(0)=I and R_h=G_0^{-1}Y_0^*Y_h.
    R = [invG*star(Y[0])*y for y in Y]
    J = [Y[0]]
    for h in range(1, len(Y)):
        J.append(Y[h]-sum((J[h-j]*R[j] for j in range(1,h+1)), acb_mat(dim,8)))
    result = [invG*star(J[1])*J[1]]
    for h in range(2, len(J)):
        result += [invG*star(J[1])*J[h], invG*star(J[h])*J[1]]
    return result


def verify(n, choices):
    ctx.prec = BITS
    data = choices[str(n)]
    g = generators(n, build(n), data["rows"], data["cols"])
    require(len(data["brackets"])+len(g) == 64, "need exactly 64 words")
    for i, j in data["brackets"]:
        require(0 <= i < j < len(g), "word is not a bracket of earlier words")
        g.append(g[i]*g[j]-g[j]*g[i])
    # Rows are flattened complex matrices. A nonzero complex determinant suffices.
    W = acb_mat([a.entries() for a in g])
    det = W.det()
    require(det.is_finite() and not det.contains(0), "determinant not certified")
    inverse(W)
    print(f"N={n}, L={2*n+1}, m={5-n}, 64 independent words, |det| = {abs(det).str(16)}")
    return det


if __name__ == "__main__":
    choices = json.loads((ROOT/"choices.json").read_text(encoding="utf-8"))
    for n in (3, 4):
        verify(n, choices)
