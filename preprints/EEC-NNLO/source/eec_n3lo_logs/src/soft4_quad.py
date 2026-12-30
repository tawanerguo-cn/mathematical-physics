"""Numerical quadrature of the scalar phase sum for the four-leaf soft tree.

Integrates the positive projective kernels after the B Mellin integral.
Uses a pulling triangulation and product Gauss-Jacobi quadrature with
the exact endpoint exponents. This is a cross-check, not a zero test.
"""

import itertools, math, cmath
from pathlib import Path
from functools import lru_cache
import numpy as np
import sympy as sp
from scipy.special import roots_jacobi
from common import RESULTS, save_result, read_result
from fan import fan, fmpz_mat
from soft4 import pos, assignment, x, pairs


def triangles(V, M):
    # M = support-point by ray incidence, grouped by support.
    @lru_cache(None)
    def rank(face):
        return fmpz_mat(V[list(face)].tolist()).rank() if face else 0

    d = V.shape[1]
    cones = {frozenset(range(len(V)))}
    constraints = set()
    for F in M:
        S = {frozenset(np.where(row)[0].tolist()) for row in F}
        constraints.update(S)
        cones = {c & s for c in cones for s in S if rank(c & s) == d}

    @lru_cache(None)
    def tri(face):
        k = rank(face)
        i = min(face)
        if k == len(face):
            return [tuple(sorted(face))]
        parts = {face & s for s in constraints if i not in s and rank(face & s) == k - 1}
        assert parts
        return [(i, *ids) for child in sorted(parts, key=lambda h: sorted(h)) for ids in tri(child)]

    found = sorted(tuple(sorted(ids)) for c in cones for ids in tri(c))
    assert len(found) == len(set(found))
    # Every codimension-one face occurs exactly twice on the complete fan.
    from collections import Counter

    assert set(Counter(t for h in found for t in itertools.combinations(h, d - 1)).values()) == {2}
    return found


@lru_cache(None)
def grid(a, n):
    r, w = roots_jacobi(n, 0, a - 1)
    return (1 + r) * 0.5, w * (0.5**a)


@lru_cache(None)
def nodes(weights, n):
    x0, z = zip(*(grid(float(y), n) for y in weights))
    Y = np.stack([h.ravel() for h in np.meshgrid(*x0, indexing="ij")], axis=1)
    W = np.prod(np.stack(np.meshgrid(*z, indexing="ij")), axis=0).ravel()
    return Y, W


def phase(a, b, e):
    sign = [1 if s == "L" else -1 for s in a]
    E = sign[3] * sign[4] * sign[5] * cmath.exp(1j * math.pi * sign[3] * e / 2)
    # Number of independent virtual Gaussian integrals: number of
    # uncut edges of one colour minus internal soft vertices of that colour.
    for s in (1, -1):
        cuts = sum(sign[i] == sign[j] == s for i, j in ((0, 4), (1, 4), (2, 5), (3, 5), (4, 5)))
        v = cuts - sum(j == s for j in sign[4:])
        assert v >= 0
        E *= (1j * s) ** cuts * (1j * s * cmath.exp(-1j * math.pi * b * s)) ** v
    return E


def calculate_one(a, orders, aligned=True, h=1.25, e=1.0):
    U, D, C, real = pos(a)
    P = 3 * h - 2
    # Arbitrary positive pair coefficients; in the aligned case take a
    # fixed ratio t_Xe/t_X0=2 or 1/2 according to the two endpoint sides.
    if aligned:
        i, j = (2, 1) if a[1:3] == "LL" else (1, 2)
        vals = [i, j, 3, 0, 2 * i, 2 * j]
    else:
        vals = [2, 3, 5, 7, 11, 13]
    Z = dict(zip(pairs, vals))
    X = sum(C[q] * Z[q] for q in pairs if q[1] != 3)
    Y = sum(C[q] * Z[q] for q in pairs if q[1] == 3)
    polys = [sp.Poly(t, *x) for t in (U, D, X, Y)]
    degree = np.asarray([-h - 1, P, e - P, -e])
    char = np.asarray([1.0 if i not in real else -h for i in range(4)])
    coeff = [np.array(H.coeffs(), dtype=float) for H in polys]
    S = [np.asarray(H.monoms(), dtype=np.int64)[:, :4] for H in polys]
    V, _ = fan(S)
    W = [s @ V.T for s in S]
    M = [z == z.min(0) for z in W]
    slopes = np.stack([z.min(0) for z in W]).T @ degree + V @ char
    assert np.min(slopes) > 0
    charts = triangles(V, M)
    sums = np.zeros(len(orders))
    for chart in charts:
        ax = list(chart)
        A = V[ax]
        det = abs(int(fmpz_mat(A.tolist()).det()))
        assert det > 0
        pieces = []
        for z in W:
            z = z[:, ax] - z[:, ax].min(0)
            assert (z == 0).all(1).any()
            pieces.append(z)
        for u, n in enumerate(orders):
            data, weight = nodes(tuple(slopes[ax]), n)
            log = np.log(data)
            Z = np.zeros(len(log))
            for c, r, v in zip(coeff, degree, pieces):
                Z += r * np.log(np.exp(log @ v.T) @ c)
            sums[u] += det * (weight @ np.exp(Z))
    sums *= math.gamma(e) * math.gamma(P - e)
    return len(charts), sums, phase(a, h - 1, e)


def check(base=RESULTS, orders=(4, 8), both=True, write=True, noninteger=False):
    h, e = (4 / 3, 5 / 6) if noninteger else (1.25, 1.0)
    rows = []
    groups = {}
    for aligned in [True, False] if both else [True]:
        for w in read_result("order5_summary.json", base)["all_soft"]:
            a = assignment(w)
            k, M, phase0 = calculate_one(a, orders, aligned, h, e)
            print(a, k, phase0, M, flush=True)
            rows.append(
                dict(
                    aligned=aligned,
                    word=w,
                    assignment=a,
                    charts=k,
                    phase=[phase0.real, phase0.imag],
                    values=M.tolist(),
                )
            )
            groups.setdefault(("aligned_" if aligned else "separated_") + a[1:3], []).append(phase0 * M)
    err = {}
    for k, terms in groups.items():
        S = np.stack(terms)
        err[k] = (np.abs(np.sum(S, axis=0)) / np.sum(np.abs(S), axis=0)).tolist()
    print(err, flush=True)
    out = dict(
        h="4/3" if noninteger else "5/4",
        e="5/6" if noninteger else "1",
        orders=list(orders),
        residual=err,
        rows=rows,
    )
    filename = "soft4_phases.json" if noninteger else "soft4_quadrature.json"
    if write:
        save_result(filename, out, base)
    return out


if __name__ == "__main__":
    import argparse

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    p.add_argument("--orders", type=int, nargs="+", default=[4, 8])
    p.add_argument("--noninteger", action="store_true")
    opt = p.parse_args()
    check(opt.out, opt.orders, noninteger=opt.noninteger)
