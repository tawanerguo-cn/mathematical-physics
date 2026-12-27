"""Check the nested two-forest rays of Section 21. Standard library only."""

import argparse
from collections import Counter, defaultdict
from heapq import heappop, heappush
from itertools import combinations
from pathlib import Path

from common import RESULTS, digest, save_result


def diagram(p, cubic=False):
    """Names on opposite sides are local. Labels on cut legs are shared."""
    assert p >= 2
    left = [("O", "F2", 0), ("O", "X1", 1)]
    right = [("R", "P", 1), ("R", "F2", 0)]
    ml = {"1": f"X{p}", "2": f"T{p}"}
    mr = {"1": "P", "2": "P"}
    stars = []
    x, t, a, b, inner_a = {}, {}, {}, {}, {}
    inner_t = {}
    prev = "T1"
    for i in range(2, p + 1):
        f = f"F{i}"
        if i < p:
            fork = [(f, f"D{i}", 0), (f, f"F{i + 1}", 0)]
            left += fork
            right += fork
            f = f"D{i}"
        A, B, X, T = (f"{s}{i}" for s in "ABXT")
        ml[A], ml[B] = A, B
        mr[A] = mr[B] = f
        a0 = f"U{i}" if cubic else A
        a[i], b[i], x[i], t[i] = range(len(left), len(left) + 4)
        left += [(f, a0, i - 1), (f, B, i - 1), (f"X{i - 1}", X, i), (prev, T, i)]
        y = tuple(range(len(left), len(left) + 3))
        left += [(f"Y{i}", v, 2 * i - 1) for v in (X, T, a0)]
        z = tuple(range(len(left), len(left) + 3))
        left += [(f"Z{i}", v, 2 * i - 2) for v in (prev, A, B)]
        stars.extend((y, z))
        if cubic:
            inner_a[i] = len(left)
            left.append((a0, A, i - 1))
        prev = T
        if cubic and i < p:
            inner_t[i] = len(left)
            prev = f"V{i}"
            left.append((T, prev, i))
    t[1] = len(left)
    left.append(("X1", "T1", 1))
    return left, right, ml, mr, stars, (x, t, a, b, inner_a, inner_t)


def vertices(edges):
    return {v for a, b, _ in edges for v in (a, b)}


def check_block(edges):
    """No left-side bridge or proper articulation block is being suppressed."""
    adj = defaultdict(set)
    for a, b, _ in edges:
        assert a != b and b not in adj[a]
        adj[a].add(b)
        adj[b].add(a)
    for banned in adj:
        remaining = set(adj) - {banned}
        stack = [remaining.pop()]
        while stack:
            others = adj[stack.pop()] & remaining
            remaining -= others
            stack.extend(others)
        assert not remaining


def components(edges, chosen, root):
    """None if cyclic. Otherwise return the vertices outside the root component."""
    cc = {v: {v} for v in vertices(edges)}
    for j in chosen:
        a, b, _ = edges[j]
        if b in cc[a]:
            return None
        part = cc[a] | cc[b]
        for v in part:
            cc[v] = part
    return vertices(edges) - cc[root]


def check_flow(edges, marks, root, tree, anti, expected_four):
    # The unique tree path from leg 1 to the antiquark contains the current.
    assert components(edges, tree, root) == set()
    degree = Counter(v for a, b, _ in edges for v in (a, b))
    degree.update(marks.values())
    degree[root] += 1
    assert set(degree.values()) <= {3, 4}
    assert {v for v, d in degree.items() if d == 4} == expected_four
    qdeg = Counter([marks["1"], marks[anti]])
    for j in tree:
        off = components(edges, tree - {j}, root)
        if (marks["1"] in off) != (marks[anti] in off):
            qdeg.update(edges[j][:2])
    assert qdeg[root] == 2 and all(d == 2 and degree[v] == 3 for v, d in qdeg.items())
    return sum(d - 2 for v, d in degree.items() if v != root)


def determinant(matrix):
    """Bareiss elimination over the integers."""
    a = [row[:] for row in matrix]
    n = len(a)
    assert all(len(row) == n for row in a)
    den = sign = 1
    for i in range(n - 1):
        if a[i][i] == 0:
            j = next(j for j in range(i + 1, n) if a[j][i])
            a[i], a[j] = a[j], a[i]
            sign = -sign
        pivot = a[i][i]
        assert pivot
        for j in range(i + 1, n):
            if a[j][i] == 0 and pivot == den:
                continue
            for k in range(i + 1, n):
                z = a[j][k] * pivot - a[j][i] * a[i][k]
                assert z % den == 0
                a[j][k] = z // den
            a[j][i] = 0
        den = pivot
    return sign * a[-1][-1]


def heights(p, cubic):
    h = {"O": 0, "X1": 1, "T1": 1}
    for i in range(2, p + 1):
        h[f"F{i}"] = 0
        if i < p:
            h[f"D{i}"] = 0
            if cubic:
                h[f"V{i}"] = i
        if cubic:
            h[f"U{i}"] = i - 1
        for s, d in zip("XTABYZ", (i, i, i - 1, i - 1, 2 * i - 1, 2 * i - 2)):
            h[f"{s}{i}"] = d
    return h


def check_paths(edges, h, marks):
    adj = defaultdict(list)
    assert set(h) == vertices(edges)
    for a, b, d in edges:
        assert d == max(h[a], h[b])
        if "O" not in (a, b):
            adj[a].append((b, d - h[a]))
            adj[b].append((a, d - h[b]))
    for s, u in marks.items():
        todo, dist = [(0, u)], {}
        while todo:
            cost, v = heappop(todo)
            if v in dist:
                continue
            dist[v] = cost
            for w, step in adj[v]:
                if w not in dist:
                    heappush(todo, (cost + step, w))
        for t, v in marks.items():
            if t != s:
                # Some individual pairs (e.g. 1,B3) need not attain the bound.
                pair = {s, t}
                bound = int(pair in ({"1", "2"}, {"1", "J"}))
                if pair == {"2", "J"}:
                    assert h[v] - dist[v] == h[marks["J"]]
                else:
                    assert h[v] - dist[v] <= bound, (s, t, dist)


def family(p, cubic=False, extra=False):
    left, right, ml, mr, stars, indices = diagram(p, cubic)
    x, t, a, b, inner_a, inner_t = indices
    h = heights(p, cubic)
    if extra:
        ml["J"] = f"T{p}"
        right.append((mr[f"B{p}"], "Q", 0))
        mr["J"] = mr[f"B{p}"] = "Q"
        if cubic:
            ml["2"] = "W"
            h["W"] = p
            left[stars[-2][1]] = (f"Y{p}", "W", 2 * p - 1)
            left.append((f"T{p}", "W", p))
    E = len(left)
    n = len(ml)
    loop = E - len(vertices(left)) + 1
    assert n == 2 * p + extra and loop == 4 * (p - 1)
    assert E == (14 * p - 14 + extra if cubic else 12 * p - 11)
    assert set(ml) == set(mr)
    check_block(left)
    all_arms = set().union(*stars)
    tree = (set(range(E)) - all_arms) | {s[0] for s in stars}
    four = set() if cubic else ({f"A{i}" for i in range(2, p + 1)} | {f"T{i}" for i in range(2, p)})
    if extra and not cubic:
        four.add(f"T{p}")
    g_left = check_flow(left, ml, "O", tree, f"B{p}", four)
    rt = set(range(len(right)))
    g_right = check_flow(right, mr, "R", rt, f"B{p}", set())
    assert (g_left, g_right) == (10 * (p - 1) + extra, 2 * (p - 1) + extra)
    assert g_left + g_right == 2 * (n - 2 + loop) == 2 * (6 * (p - 1) + extra)
    for j, (_, _, d) in enumerate(right):
        off = components(right, rt - {j}, "R")
        labels = {s for s, v in mr.items() if v in off}
        assert len(labels) >= 2 and (labels == {"1", "2"} if d else not labels & {"1", "2"})
        if not d:
            assert labels - {"J"}
    check_paths(left, h, ml)
    d = [edge[-1] for edge in left]
    tree_cost = sum(d[j] for j in tree)
    assert tree_cost == sum(h.values())
    # Each row is a tied minimum tree or two-forest minus this fixed tree.
    rows = []

    def add(chosen, pair=None):
        off = components(left, chosen, "O")
        assert off is not None
        if pair is None:
            assert not off and len(chosen) == len(tree)
        else:
            assert len(chosen) == len(tree) - 1 and len(set(pair)) == 2
            assert all(ml[k] in off for k in pair)
        w = int(pair is not None and set(pair) == {"1", "2"})
        row = [int(j in chosen) - int(j in tree) for j in range(E)]
        cj = int(pair is not None and set(pair) == {"2", "J"})
        assert w + cj * p + sum(v * e for v, e in zip(row, d)) == 0
        if extra:
            row.append(cj)
        rows.append([w] + row)

    def through(star, arms, cuts, pair):
        add((tree - {star[0]} - set(cuts)) | {star[k] for k in arms}, pair)

    for s in stars:
        for j in s[1:]:
            add((tree - {s[0]}) | {j})
    for j, weight in enumerate(d):
        if weight == 0:
            off = components(left, tree - {j}, "O")
            labels = sorted(k for k, v in ml.items() if v in off)
            assert len(labels) >= 2 and not set(labels) & {"1", "2"}
            add(tree - {j}, labels[:2])
    add(tree - {1}, ("1", "2"))
    for i in range(2, p + 1):
        Y, Z = stars[2 * i - 4 : 2 * i - 2]
        A, B = f"A{i}", f"B{i}"
        through(Y, (0, 1), (x[i], t[i]), ("1", "2"))
        through(Y, (0, 2), (x[i], a[i]), ("1", A))
        through(Y, (1, 2), (t[i], a[i]), ("2", A))
        through(Z, (0, 1), (t[i - 1], a[i]), ("2", A))
        through(Z, (0, 2), (t[i - 1], b[i]), ("2", B))
        through(Z, (1, 2), (a[i], b[i]), (A, B))
        if i == 2:
            through(Z, (0, 1), (1, a[i]), ("1", A))
        if i in inner_a:
            through(Z, (1, 2), (inner_a[i], b[i]), (A, B))
        if i - 1 in inner_t:
            through(Z, (0, 1), (inner_t[i - 1], a[i]), ("2", A))
    if extra:
        add(tree - {t[p]}, ("2", "J"))
        if cubic:
            through(stars[-2], (0, 1), (x[p], E - 1), ("1", "2"))
    minor = determinant([r[1:] for r in rows])
    assert abs(minor) == 1
    m = 1 + sum(d) - tree_cost + extra * p
    assert m == 4 * p * p - 2 * p - 1 + extra * p and max(d) == 2 * p - 1
    return dict(
        p=p,
        cubic=cubic,
        N=n,
        loops=loop,
        k=n - 2 + loop,
        slope=m,
        max_d=max(d),
        max_c=extra * p,
        four_gluon=len(four),
        left_edges=E,
        left_tree_weight=tree_cost,
        minor=minor,
        rows_sha256=digest(rows),
    )


def exhaustive(cubic):
    """At p=2, evaluate every spanning tree and two-forest independently."""
    edges, right, marks, _, _, _ = diagram(2, cubic)
    n = len(vertices(edges))
    E = len(edges)
    pairs = list(combinations(marks, 2))
    sets = {k: [] for k in [()] + pairs}
    for size in [n - 1, n - 2]:
        for subset in combinations(range(E), size):
            off = components(edges, subset, "O")
            if off is None:
                continue
            weight = sum(edges[j][2] for j in subset)
            for pair in pairs if off else [()]:
                if all(marks[label] in off for label in pair):
                    sets[pair].append((weight, subset))
    optimum = min(sets[()])[0]
    summary, active = {}, []
    for pair, choices in sets.items():
        key = ",".join(pair) if pair else "tree"
        w = int(pair == ("1", "2"))
        cost = min(choices)[0]
        assert cost + w == optimum
        best = [list(s) for d, s in choices if d == cost]
        summary[key] = dict(total=len(choices), weight=cost, active=len(best))
        active.extend([w] + [int(j in s) for j in range(E)] for s in best)
    rows = [[a - b for a, b in zip(r, active[0])] for r in active[1:]]
    # Select independent rows over a prime. The actual certificate is the integer minor.
    basis, indices, prime = {}, [], 1000003
    for pos, row in enumerate(rows):
        v = row[1:]
        for j in sorted(basis):
            v = [(x - v[j] * y) % prime for x, y in zip(v, basis[j])]
        if any(v):
            j = next(j for j, x in enumerate(v) if x)
            inv = pow(v[j], -1, prime)
            basis[j] = [(a * inv) % prime for a in v]
            indices.append(pos)
    assert len(indices) == E
    minor = determinant([rows[i][1:] for i in indices])
    assert abs(minor) == 1
    if not cubic:
        keys = [()] + pairs
        assert [len(sets[k]) for k in keys] == [307, 237, 186, 144, 221, 181, 212]
        assert indices == [0, 1, 2, 5, 8, 11, 20, 23, 26, 29, 32, 44, 47]
    return dict(
        cubic=cubic,
        labels=marks,
        edges=[list(x) for x in edges],
        right_edges=[list(x) for x in right],
        counts=summary,
        left_rank=E,
        minor=minor,
        row_indices=indices,
        rows_sha256=digest(rows),
    )


def compute():
    sizes = (2, 3, 4, 5, 8, 12)
    return dict(
        exhaustive=[exhaustive(c) for c in (False, True)],
        family=[family(p, c) for p in sizes for c in (False, True)],
        extra_spectator=[family(p, c, True) for p in sizes for c in (False, True)],
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    args = parser.parse_args()
    result = compute()
    save_result("nested.json", result, args.out)
    count = len(result["family"]) + len(result["extra_spectator"])
    print("Both sixth-order supports and all", count, "family checks passed.")
