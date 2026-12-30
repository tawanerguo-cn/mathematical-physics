"""Marked endpoint counterexamples of Section 21b. Uses the cubic graph of Section 21."""

import argparse
from functools import lru_cache
from heapq import heappop, heappush
from itertools import combinations
from pathlib import Path

from common import RESULTS, digest, save_result
from nested import check_block, check_flow, components, determinant, diagram, heights, vertices


def networks(p, s):
    assert p >= 2 and s in (1, 2)
    edges, right, mark, rm, stars, idx = diagram(p, True)
    h = heights(p, True)
    extra = {}
    right[0] = ("R", "P", 1 + s * (p - 1))
    for leg in ["2"] if s == 1 else ["1", "2"]:
        # The spectator, rather than the measured leg, occupies the outer point.
        v = "W" + leg
        mark["J" + leg] = v
        h[v] = p
        edges[stars[-2][int(leg) - 1]] = (f"Y{p}", v, 2 * p - 1)
        extra[leg] = len(edges)
        edges.append((mark[leg], v, p))
        Q = "Q" + leg
        right.append((rm[f"B{p}"], Q, 0))
        rm[f"B{p}"] = rm["J" + leg] = Q
    return edges, mark, h, stars, idx, extra, right, rm


def pair_orders(edges, mark, height):
    adj = {v: [] for v in height}
    assert set(adj) == vertices(edges)
    for a, b, d in edges:
        assert d == max(height[a], height[b])
        if "O" not in (a, b):
            adj[a].append((b, d - height[a]))
            adj[b].append((a, d - height[b]))
    growth = {}
    for label, u in mark.items():
        todo, dist = [(0, u)], {}
        while todo:
            cost, v = heappop(todo)
            if v in dist:
                continue
            dist[v] = cost
            for w, step in adj[v]:
                if w not in dist:
                    heappush(todo, (cost + step, w))
        for other, v in mark.items():
            if label != other:
                growth[label, other] = height[v] - dist[v]
    assert all(growth[j, i] == d for (i, j), d in growth.items())
    return growth


def exhaustive(s):
    """Independently enumerate all one-side minima at p=2."""
    edges, mark, h, *_ = networks(2, s)
    orders = pair_orders(edges, mark, h)
    table = {p: [] for p in [()] + list(combinations(mark, 2))}
    for size in [len(h) - 1, len(h) - 2]:
        for cols in combinations(range(len(edges)), size):
            off = components(edges, cols, "O")
            if off is None:
                continue
            cost = sum(edges[j][2] for j in cols)
            if not off:
                table[()].append(cost)
            else:
                for pair in combinations((k for k, v in mark.items() if v in off), 2):
                    table[pair].append(cost)
    optimum = min(table[()])
    counts = {}
    for pair, costs in table.items():
        best = min(costs)
        growth = optimum - best
        assert growth == (orders[pair] if pair else 0)
        counts[",".join(pair) or "tree"] = dict(
            total=len(costs), active=costs.count(best), minimum=best, growth=growth
        )
    return dict(s=s, edges=[list(e) for e in edges], labels=mark, counts=counts)


@lru_cache(None)
def local_certificate(p, s):
    edges, mark, h, stars, idx, extra, right, rm = networks(p, s)
    check_block(edges)
    n = len(edges)
    assert n == 14 * p - 14 + s and n - len(h) + 1 == 4 * (p - 1)
    assert set(mark) == set(rm) and len(mark) == 2 * p + s
    d = [e[2] for e in edges]
    tree = (set(range(n)) - set().union(*stars)) | {arms[0] for arms in stars}
    g = check_flow(edges, mark, "O", tree, f"B{p}", set())
    assert g == 10 * (p - 1) + s
    tc = sum(d[j] for j in tree)
    assert tc == sum(h.values())
    q = sum(d) - tc
    assert q == 4 * p * p - 2 * p - 2
    o = pair_orders(edges, mark, h)
    probes = ("1" if s == 1 else "J1", "J2")
    low = set(mark) - {"1", "2", "J1", "J2"}
    assert all(order <= 0 for (i, j), order in o.items() if i in low or j in low)
    assert all(o[i, "J" + i] == p for i in extra)
    assert all(o[i, j] == 1 for i in ("1", "J1") if i in mark for j in ("2", "J2"))
    # Check each left active equality with an actual spanning tree or forest.
    # Coordinates: (c_J2,d_1,...,d_n). A distinguished pair contributes c_J2.
    rows = []

    def add(cols, pair=None):
        off = components(edges, cols, "O")
        assert off is not None
        if pair is None:
            assert not off and len(cols) == len(tree)
        else:
            assert len(cols) == len(tree) - 1 and all(mark[i] in off for i in pair)
        growth = tc - sum(d[j] for j in cols)
        distinguished = int(pair is not None and set(pair) == set(probes))
        assert growth == distinguished
        if pair is not None:
            assert growth == o[pair] and (distinguished or set(pair) & low)
        rows.append([-distinguished] + [int(j in tree) - int(j in cols) for j in range(n)])

    def through(star, arms, cuts, pair):
        add((tree - {star[0]} - set(cuts)) | {star[k] for k in arms}, pair)

    for y in stars:
        for j in y[1:]:
            add((tree - {y[0]}) | {j})
    for j, weight in enumerate(d):
        if weight == 0:
            off = components(edges, tree - {j}, "O")
            labels = sorted(i for i in low if mark[i] in off)
            assert len(labels) >= 2
            add(tree - {j}, tuple(labels[:2]))
    add(tree - {1}, probes)
    cross = rows[-1][1:]
    x, t, a, b, inner_a, inner_t = idx
    for i in range(2, p + 1):
        Y, Z = stars[2 * i - 4 : 2 * i - 2]
        A, B = f"A{i}", f"B{i}"
        through(Y, (0, 1), (x[i], t[i]), probes)
        through(Y, (0, 2), (x[i], a[i]), (probes[0], A))
        through(Y, (1, 2), (t[i], a[i]), (probes[1], A))
        through(Z, (0, 1), (t[i - 1], a[i]), (probes[1], A))
        through(Z, (0, 2), (t[i - 1], b[i]), (probes[1], B))
        through(Z, (1, 2), (a[i], b[i]), (A, B))
        through(Z, (1, 2), (inner_a[i], b[i]), (A, B))
        if i == 2:
            through(Z, (0, 1), (1, a[i]), (probes[0], A))
        else:
            through(Z, (0, 1), (inner_t[i - 1], a[i]), (probes[1], A))
    Y = stars[-2]
    through(Y, (0, 1), (x[p], extra["2"]), probes)
    if s == 2:
        through(Y, (0, 1), (extra["1"], t[p]), probes)
    # The leading measured y_{i,Ji} can use the tree with just its entry cut.
    scale_cols = {}
    for i in extra:
        j = x[p] if i == "1" else t[p]
        off = components(edges, tree - {j}, "O")
        assert mark[i] in off and mark["J" + i] in off and d[j] == p
        scale_cols[i] = j
    assert len(rows) == n
    return d, q, o, rows, cross, scale_cols, g, right, rm


def certify(p, s, copies):
    d, q, o, rows, cross, cols, g, right, rm = local_certificate(p, s)
    assert copies in (1, 2)
    marked = list(cols)
    # Variables after using R to set c_low=0: w, c_Ji, each loop block, tree bridges.
    w = 0
    c = {i: j + 1 for j, i in enumerate(marked)}
    off = 1 + s
    start = off + copies * len(d)
    tree = right if copies == 1 else []
    vec = [1] * (1 + s) + d * copies + [e[2] for e in tree]
    matrix = []

    def put(coeff):
        row = [0] * len(vec)
        for col, a in coeff:
            row[col] += a
        assert sum(a * b for a, b in zip(row, vec)) == 0
        matrix.append(row)

    for j in range(copies):
        for row in rows:
            put([(c["2"], row[0])] + [(off + j * len(d) + i, x) for i, x in enumerate(row[1:]) if x])
    # K's W/T tie, after cancelling identical leading measured y factors.
    put([(off + i, a) for i, a in enumerate(cross) if a] + [(w, -1)])
    if s == 2:
        # The reverse single-edge term in D0 also ties its constant.
        put([(off + i, a) for i, a in enumerate(cross) if a] + [(c["1"], -1)])
    if copies == 1:
        rt = set(range(len(tree)))
        gtree = check_flow(tree, rm, "R", rt, f"B{p}", set())
        assert gtree == 2 * p + s - 2
        masks = []
        for j in rt:
            side = components(tree, rt - {j}, "R")
            tags = frozenset(i for i in rm if rm[i] in side)
            masks.append(tags)
            if j == 0:
                assert tags == {"1", "2"}
                put(
                    [(start + j, 1), (w, -1)]
                    + [(off + t, -1) for t in cols.values()]
                    + [(c[i], 1) for i in marked]
                )
            else:
                assert len(tags) >= 2 and not tags & {"1", "2"}
                assert any(i.startswith(("A", "B")) for i in tags)
                put([(start + j, 1)])
        assert len(set(masks)) == len(tree)
    else:
        gtree = g
    minor = determinant([r[1:] for r in matrix])
    assert abs(minor) == 1
    k = 2 * p + s - 2 + copies * 4 * (p - 1)
    assert 2 * k == g + gtree
    # A,B growth and marker potential orders from the two side Green functions.
    low = {i for i, _ in o if i.startswith(("A", "B"))}
    spectators = low | {"J" + i for i in marked}
    power = {i: int(i.startswith("J")) for i in spectators}
    assert all(o[i, j] <= power[j] for i in spectators for j in spectators if i != j)
    ab = [max([0] + [o[i, j] - power[j] for j in spectators]) for i in ("1", "2")]
    assert ab == ([0, p - 1] if s == 1 else [p - 1, p - 1])
    assert max(o["1", j] for j in spectators) <= ab[0] + 1
    assert o["1", "2"] <= 1 + sum(ab)
    assert o["1", "J2"] == 1
    if s == 2:
        assert o["J1", "J2"] == 1
    m = 1 + s + copies * q + 2 * sum(ab)
    assert m == 1 + copies * (4 * p * p - 2 * p - 2) + s * (2 * p - 1)
    return dict(
        p=p,
        s=s,
        copies=copies,
        N=2 * p + s,
        k=k,
        slope=m,
        m_A=-ab[0],
        m_B=-ab[1],
        m_D=0,
        m_K=-sum(ab),
        u_orders_left=ab,
        u_orders_right=(ab if copies == 2 else [0, 0]),
        max_d=max(vec),
        rank=len(matrix),
        minor=minor,
        active_rows_sha256=digest(matrix),
    )


def compute():
    return dict(
        exhaustive=[exhaustive(s) for s in (1, 2)],
        rays=[certify(p, s, n) for p in (2, 3, 4, 6) for s in (1, 2) for n in (1, 2)],
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    args = parser.parse_args()
    result = compute()
    save_result("nested_mark.json", result, args.out)
    print("Two exhaustive checks and", len(result["rays"]), "marked ray certificates passed.")
