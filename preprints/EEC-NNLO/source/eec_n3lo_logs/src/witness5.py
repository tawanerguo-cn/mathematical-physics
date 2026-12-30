"""Rational certificates of an open convergence domain for all order-five moving labels."""

from functools import lru_cache
from itertools import product
from fractions import Fraction
from collections import Counter
from pathlib import Path
import argparse

from common import RESULTS, save_result, digest, freeze
import tree_routes as routes
from local_rank import external


def green(sides, c):
    n = len(c) + 2
    y = [[0] * n for _ in range(n)]
    for root, vertices, edges, at in sides:
        links = [(i, j, routes.Val(q)) for i, j, q in edges]
        _, v = external(routes.Val(0), [(root, vertices, links, at)], n)
        for i in range(n):
            for j in range(n):
                if i != j:
                    y[i][j] += v[i][j]
    return tuple(tuple(-x.v if x else -100 for x in row) for row in y)


@lru_cache(None)
def forests(r):
    for_out = []
    for q in product(range(-1, r), repeat=r):
        if any(i == x for i, x in enumerate(q)):
            continue
        roots = []
        for i in range(r):
            j = i
            for _ in range(r):
                if q[j] < 0:
                    roots.append(j)
                    break
                j = q[j]
        if len(roots) == r:
            for_out.append((q, tuple(roots), tuple(q.count(i) for i in range(r))))
    assert len(for_out) == (r + 1) ** (r - 1)
    return for_out


@lru_cache(None)
def support(y):
    r = len(y) - 2
    c = (0, 0) + (1,) * (r - 2)
    e = tuple(tuple(int(i == j) for i in range(r)) for j in range(r))

    def winners(terms, target):
        assert max(z for z, m in terms) == target
        return tuple(sorted({m for z, m in terms if z == target}))

    T = [
        winners([(0, (0,) * r)] + [(y[j][i + 2] - c[i], e[i]) for i in range(r)], 1 - j) for j in (0, 1)
    ]
    D = []
    W = []
    for f, roots, d in forests(r):
        order = sum(y[i + 2][t + 2] - c[t] for i, t in enumerate(f) if t != -1)
        D.append((order, d))
        W.append((order + y[0][1], d))
        for i, j in enumerate(roots):
            W.append(
                (order + y[1][i + 2] + y[0][j + 2] - c[i], tuple(q + (m == i) for m, q in enumerate(d)))
            )
    return (e[:2], *T, winners(D, r - 3), winners(W, r - 1))


def anchored(sides, c, y):
    """Tropical bounds used for the minus-component light-cone calculation.
    The roles in this routine are s,h,a,b,j followed by zero to two soft lines.
    """
    from graphs import shape

    n = len(y)
    hard = {2, 3}
    soft = set(range(5, n))
    assert c == [0, 0] + [1] * (n - 4)
    assert y[2][3] <= 0 and y[0][1] <= 1
    assert y[0][4] == 2 and y[1][4] == 1 and max(y[4][i] for i in hard) <= 0
    assert all(y[1][i] <= c[i - 2] and y[0][i] <= c[i - 2] + 1 for i in range(2, n))
    assert all(y[4][i] <= 1 and max(y[i][k] for k in hard) <= 1 for i in soft)
    assert all(y[i][k] <= 2 for i in soft for k in soft if i != k)
    seen = hard.copy()
    for _ in soft:
        seen.update(x for x in soft - seen if any(y[x][i] == 1 + c[i - 2] for i in seen))
    assert soft <= seen
    loops = 0
    for side in sides:
        # U is the full determinant of the loop quadratic form on the pure soft edges.
        root, vs, edges, at, d = routes.side_key(side)
        loops += len(edges) - vs.bit_count() + 1
        if len(edges) == vs.bit_count() - 1:
            continue
        rec = []
        e, blocks = shape((root, vs, edges, at), rec)
        for block, which in zip(blocks, rec):
            q = [d[edges.index(z)] for z in which]
            assert max(sum(q[i] for i in v) for v in block[2]) == 2 * block[1]
    assert loops == 7 - n


def profiles():
    data = Counter()
    for t in routes.templates():
        kind, place, ns, l, r = t
        g = routes.graph(t)
        for s, a, b in product("LR", repeat=3):
            flag = s + ns + a + b
            out = routes.cut(g, flag)
            if out is None or (kind == "D-" and a == "L") or (kind == "W-N" and s == "L"):
                continue
            sides, c, cross = out
            y = green(sides, c)
            anchored(sides, c, y)
            key = support(y)
            data[key, kind, flag] += 1
    assert sum(data.values()) == 4185
    return data


def matrix(key):
    r = len(key[0][0])
    out = []
    for j, seq in enumerate(key):
        for u in seq:
            out.append((*u, int(j in (3, 4))))
    return tuple(zip(*out))


def solve(key):
    from scipy.optimize import linprog

    mat = matrix(key)
    which = [j for j, seq in enumerate(key) for v in seq]
    n = len(which)
    # w_i >= t, P>0 and A+kappa>0, B+kappa>0 with the same slack
    ub = [[-int(i == j) for i in range(n)] + [1] for j in range(n)]
    bound = [0] * n
    for j in (0, 1, 2):
        if j == 0:
            ub.append([int(x == 4) - int(x == 0) for x in which] + [1])
            bound.append(0)
        else:
            ub.append([-int(x in (0, j)) for x in which] + [1])
            bound.append(-1)
    res = linprog(
        [0] * n + [-1],
        A_ub=ub,
        b_ub=bound,
        A_eq=[list(u) + [0] for u in mat],
        b_eq=[1] * len(mat),
        bounds=(0, None),
        method="highs",
    )
    if not res.success or res.x[-1] < 1e-5:
        return None
    return [Fraction(float(t)).limit_denominator(1000000) for t in res.x[:-1]]


def verify(key, ws):
    assert min(ws) > 0
    assert all(sum(q * t for q, t in zip(row, ws)) == 1 for row in matrix(key))
    offset = 0
    weights = []
    for v in key:
        weights.append(sum(ws[offset : offset + len(v)]))
        offset += len(v)
    assert offset == len(ws)
    R, A, B, D, W = weights
    assert R > W and R + A > 1 and R + B > 1 and D + W == 1
    return weights


def compute(reference=None):
    data = profiles()
    grouped = sorted(set(k[0] for k in data))
    assert len(data) == 376 and len(grouped) == 199
    records = []
    by = Counter()
    minimum = []
    used = []
    for i, k in enumerate(grouped):
        if reference is None:
            ws = solve(k)
        else:
            assert freeze(reference["records"][i]["supports"]) == k
            ws = list(map(Fraction, reference["records"][i]["positive"]))
        assert ws and len(ws) == sum(map(len, k))
        c = verify(k, ws)
        labels = sorted((a, b, s) for (u, a, b), s in data.items() if u == k)
        n = len(k[0][0]) + 2
        R, A, B, D, W = c
        minimum.extend((R - W, R + A - 1, R + B - 1))
        used.append((n - 2) * D + A + B + (n - 1) * W)
        by[n] += sum(t for a, b, t in labels)
        records.append(
            dict(n=n, supports=k, positive=list(map(str, ws)), sums=list(map(str, c)), labels=labels)
        )
    assert by == {5: 540, 6: 1755, 7: 1890}
    assert min(minimum) == Fraction(1, 80) and max(used) == Fraction(446, 59)
    return dict(
        smallest_slack=str(min(minimum)),
        max_clear=str(max(used)),
        records=records,
        by_n={str(t): v for t, v in by.items()},
        kinds=["R", "T_s", "T_h", "D", "W"],
        templates=4185,
        distinct=199,
        projected_digest=digest(grouped),
        smallest_weight=str(min(Fraction(q) for row in records for q in row["positive"])),
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, default=RESULTS)
    args = ap.parse_args()
    q = compute()
    save_result("witness5.json.gz", q, args.out)
    print(q["by_n"], q["distinct"], q["smallest_weight"], q["projected_digest"])
