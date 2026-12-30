"""Exact Schur and on-shell elimination for the two-node, four-leaf soft tree.
External vertices are N, Xe, X0, B (0..3), then Ye,Y0 (4,5)."""

import sympy as sp
import numpy as np
from itertools import combinations
from functools import lru_cache
from collections import Counter
from fan import fan
from common import RESULTS, read_result, save_result, digest

x = sp.symbols("x0:5")
edges = ((0, 4), (1, 4), (2, 5), (3, 5), (4, 5))
pairs = tuple(combinations(range(4), 2))


def assignment(w):
    B, F, G, N, X0, Xe, Y0, Ye = ("L" if s == "1" else "R" for s in w)
    assert (F, G, N) == ("L", "R", "L")
    return N + Xe + X0 + B + Ye + Y0


@lru_cache(None)
def pos(a):
    assert len(a) == 6
    m = sp.zeros(6)
    U = sp.S.One
    real = []
    for j, (i, k) in enumerate(edges):
        if a[i] != a[k]:
            real.append(j)
            continue
        m[i, i] += 1 / x[j]
        m[k, k] += 1 / x[j]
        m[i, k] -= 1 / x[j]
        m[k, i] -= 1 / x[j]
        U *= x[j]
    H = m[4:, 4:]
    U = sp.cancel(U * H.det())
    assert U != 0
    T = H.inv().applyfunc(sp.cancel)
    V = (-T * m[4:, :4]).applyfunc(sp.cancel)
    C = m[:4, :4] + m[:4, 4:] * V
    U2 = sp.zeros(6)
    U2[4:, 4:] = T
    V2 = sp.eye(6)[:, :4]
    V2[4:, :4] = V
    P = {q: -C[q] for q in pairs}
    Y = {j: V2[edges[j][0], :] + V2[edges[j][1], :] for j in real}
    G = {q: sum(U2[i, k] for i in edges[q[0]] for k in edges[q[1]]) for q in combinations(real, 2)}
    for offset, j in enumerate(real):
        v = Y[j].applyfunc(sp.cancel)
        assert sp.cancel(sum(v[i] * (1 if a[i] == "L" else -1) for i in range(4))) == 0
        for i, k in pairs:
            P[i, k] += v[i] * v[k] / x[j]
        for n in real[offset + 1 :]:
            Y[n] += G[j, n] * v / x[j]
        for i, k in combinations(real[offset + 1 :], 2):
            G[i, k] += G[j, i] * G[j, k] / x[j]
    P = {q: sp.cancel(f) for q, f in P.items()}
    D = sp.S.One
    for f in P.values():
        D = sp.lcm(D, sp.denom(f))
    positive = {q: sp.cancel(f * D) for q, f in P.items()}
    assert all(f and all(r > 0 for r in sp.Poly(f, *x).coeffs()) for f in [D, U, *positive.values()])
    return U, D, positive, real


def supp(f, ex=()):
    p = sp.Poly(f, *x, *ex)
    assert all(c > 0 for c in p.coeffs())
    assert len({sum(v[:5]) for v in p.monoms()}) == 1
    return np.delete(np.asarray(p.monoms(), dtype=np.int64), 4, axis=1)


def projective(a, kind):
    # phi values of U (forest), D (common denominator), X (two distinct N-A pairs),
    # Y (pairs touching B), Z (pair of aligned A legs).
    U, D, C, real = pos(a)
    z = sp.Symbol("z")
    e, h, l, g, j, r = sp.symbols("e h l g j r")
    p = 3 * h - 2
    deg = [1 if i not in real else -h for i in range(4)]
    facets = [U, D]
    cf = [-h - 1, p]
    ex = ()
    if kind == "cutpow":
        # Change the common virtual power. Cut radial masses separately dominated.

        # alpha exponents increased -> radial decay exponent decreases
        p = 3 * h - 2 - (5 - len(real)) * (l - 1)
        deg = [l if i not in real else -h for i in range(4)]
        facets += [sum(C.values())]
        cf = [-h - 1, p, -p]
    if kind == "B":
        X = C[0, 1] + C[0, 2]
        Y = sum(C[i, 3] for i in range(3))
        Z = C[1, 2]
        facets.extend((X + Z, Y))
        cf.extend((e - p, -e))
    if kind == "mb":
        X = C[0, 1] + C[0, 2]
        Y = sum(C[i, 3] for i in range(3))
        Z = C[1, 2]
        facets.extend((X, Y, Z))
        cf.extend((e + j - p, -e, -j))
    if kind in ("int", "aligned"):
        # z is the ratio of the second independent A length to the first; choose
        # a chart which has t_E=1,t_0=... or vice versa according to side.
        ex = (z,)
        if a[1:3] == "LL":
            tE, t0 = 1 + z, sp.S.One
        elif a[1:3] == "RR":
            tE, t0 = sp.S.One, 1 + z
        else:
            tE, t0 = sp.S.One, z
        X = C[0, 1] * tE + C[0, 2] * t0
        W = C[0, 3]
        Y = C[1, 3] * tE + C[2, 3] * t0
        Z = C[1, 2] * tE * t0
        # K=(X rA + W rB + Y rA rB + delta Z rA^2)^-p
        # integrate rA with aggregate power g, rB with e. Mellin delta weight j.
        # denominators X^{p-j-e}, W^{p-j-(g-2j)}, Y^{g-2j+e-p+j}
        facets.extend((X, W, Y))
        cf.extend((e + j - p, g - j - p, p + j - g - e))
        if kind == "int":
            facets.append(Z)
            cf.append(-j)
        else:
            cf = [u.subs(j, 0) for u in cf]
        deg += [r]
        if a[1:3] != "RL":
            facets.append(1 + z)
            cf.append(sp.S.Zero)
    S = [supp(f, ex) for f in facets]
    V, _ = fan(S)
    M = np.stack([(V @ q.T).min(1) for q in S], axis=1)
    mat = np.column_stack([V, M])
    F = sp.Matrix(deg + cf)
    terms = (h, e, l, g, j, r)
    scale = np.array(
        [[int(f.subs({v: 0 for v in terms})), *(int(f.diff(v)) for v in terms)] for f in F]
    )
    A = mat @ scale
    shifts = []
    if kind == "aligned":
        order = lambda f: (V @ supp(f, ex).T).min(1)
        X, W, Y = map(order, facets[2:5])
        shifts = np.stack(
            [*[order(C[q]) - X - W + Y for q in pairs], order(tE) + W - Y, order(t0) + W - Y, X - Y],
            axis=1,
        )
        # The independent determinant exponent used while Taylor expanding
        # the hard block also inserts virtual lengths and inverse powers of U.
        common_order = order(D) - X - W + Y
        lengths = np.insert(V[:, :4], 4, 0, axis=1)
        extra = lengths[:, [i for i in range(5) if i not in real]] - common_order[:, None]
        critical = A[:, 1] == 0
        assert np.all(extra[critical] >= 0)
        assert np.all(extra[critical].sum(axis=1) == A[critical, 0])
        assert np.all(((3 - len(real)) * common_order - order(U))[critical] == 0)
    return V, A, shifts


def profile(base=RESULTS, write=True):
    data = read_result("order5_summary.json", base)["all_soft"]
    assignments = [assignment(w) for w in data]
    assert len(set(assignments)) == 18 and set(a[1:3] for a in assignments) == {"LL", "RL", "RR"}
    # Ordered pair (fifth normalized variable x4 is fixed to one, y optional).
    totals = Counter()
    minima = {}
    zero = Counter()
    records = []

    def margin(label, v, den):
        lo = int(np.min(v))
        assert lo > 0, (label, lo)
        if label in minima:
            assert minima[label][1] == den
        minima[label] = [min(lo, minima[label][0]) if label in minima else lo, den]

    for word, a in sorted(zip(data, assignments)):
        U, D, C, real = pos(a)
        row = dict(
            word=word,
            terminals=a[:4],
            internal=a[4:],
            real=real,
            U=str(U),
            den=str(D),
            numerator={str(i) + str(j): str(C[i, j]) for i, j in pairs},
            fans={},
        )
        for test in ("cutpow", "B", "mb", "int", "aligned"):
            V, A, T = projective(a, test)
            totals[test] += len(V)
            row["fans"][test] = dict(vectors=V.tolist(), forms=A.tolist())
            if test == "cutpow":
                for lab, point in [
                    ("D5.99_nu0.96", [200, 399, 0, 192, 0, 0, 0]),
                    ("D5.99_nu1", [200, 399, 0, 200, 0, 0, 0]),
                    ("D4.5_nu1", [200, 250, 0, 200, 0, 0, 0]),
                ]:
                    margin(lab, A @ point, 200)
            if test == "B":
                margin("B_fixed", A @ [4, 5, 4, 4, 0, 0, 0], 4)
            if test == "mb":
                margin("delta_fixed", A @ [4, 5, 2, 4, 0, 1, 0], 4)
            if test == "int":
                margin("delta_joint", A @ [4, 5, 4, 4, 6, 1, 3], 4)
            if test in ("mb", "int"):
                for v in A:
                    if any(v[i] for i in (1, 2, 4, 6)):
                        continue
                    assert v[0] > 0 and v[5] <= 0, (a, test, v)
            if test == "aligned":
                margin("aligned", A @ [4, 5, 4, 4, 6, 0, 3], 4)
                row["fans"][test]["shifts"] = T.tolist()
                for v, t in zip(A, T):
                    if v[1]:
                        continue
                    # Columns: 1,h,e,nu,g,j,r. Only the two A length
                    # exponents and short positive lengths can be exposed here.
                    assert not v[2] and v[0] + 2 * v[4] + v[6] > 0 and min(t) >= 0, (v, t)
                    zero[tuple(map(int, v))] += 1
        records.append(row)
    assert set(zero) == {(0, 0, 0, 0, 0, 0, 1), (0, 0, 0, 0, 1, 0, -1), (1, 0, 0, 0, 0, 0, 0)}
    summary = dict(
        assignments=len(records),
        by_A={k: sum(a[1:3] == k for a in assignments) for k in ("LL", "RL", "RR")},
        axes=dict(totals),
        powers=["constant", "h", "e", "nu", "g", "j", "r"],
        tensor_columns=["C01", "C02", "C03", "C12", "C13", "C23", "t1", "t2", "t3"],
        independent_of_h={str(q): n for q, n in sorted(zero.items())},
        minima=minima,
        zero_slope_tensor_checks=9 * sum(zero.values()),
        digest=digest(records),
    )
    print(summary, flush=True)
    if write:
        save_result("soft4.json.gz", records, base)
        save_result("soft4_summary.json", summary, base)
    return summary, records


if __name__ == "__main__":
    from pathlib import Path
    import argparse

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    profile(p.parse_args().out)
