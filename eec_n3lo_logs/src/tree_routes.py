"""Reconstruct the 7-particle double trees and move their soft vertices.

The stored 5- and 6-particle keys are predictions from the 7-particle
input alone. No virtual-sector catalogue is read. Run without Python -O.
"""

import argparse
from collections import Counter, defaultdict
from itertools import combinations, product
from pathlib import Path

from common import RESULTS, digest, read_result, save_result
from graphs import shape
from local_rank import external, network, prime, test_direction

L, R = "LR"
S, H, A, B, X, Y, J = (1 << i for i in range(7))
SOFT = S | X | Y
HARD = H | J | A | B
N = H | J
ALL = HARD | SOFT
KINDS = ("D+", "D-", "W-A", "W-N")


def parent(t, p, root):
    return min((m for m in (*t, root) if m & p == p and p != m), key=int.bit_count)


def cores():
    clusters = [m for m in range(1, HARD) if m & HARD == m and m.bit_count() >= 2]
    pairs = [(m, n) for m, n in combinations(clusters, 2) if m & n in (0, m, n)]
    assert len(pairs) == 15
    return pairs


def templates():
    hard = cores()
    for kind, place, ns, l, r in product(KINDS, "hjN", "LR", hard, hard):
        if N in (l if ns == L else r):
            yield kind, place, ns, l, r


def graph(template):
    """Build the labelled graph before coloring Z, a and b."""
    kind, place, ns, left, right = template
    fixed = {"P": L, "W": R, "n": ns}
    edges = {}

    def add(u, v, d):
        assert (u, v) not in edges and (v, u) not in edges
        edges[u, v] = d

    def node(t, m):
        return t + str(m)

    def end(t, m):
        return node(t, parent(left if t == L else right, m, HARD))

    for side, core in ((L, left), (R, right)):
        for m in (*core, HARD):
            fixed[node(side, m)] = side
        for m in core:
            u, v = end(side, m), node(side, m)
            if m == N and place == "N" and ns == side:
                add(u, "n", 1)
                add("n", v, 1)
            else:
                add(u, v, int(m == N))
    # The hard paths are ordered from the left source to the right one.
    paths = {}
    for bit in (A, B, J, H):
        u, v = end(L, bit), end(R, bit)
        if bit == H:
            mid = ["n"] if place == "h" else []
        if bit == J:
            mid = (["n"] if place == "j" and ns == L else []) + ["P"]
            if place == "j" and ns == R:
                mid.append("n")
        if bit == A:
            mid = {"D+": ["W", "a"], "D-": ["a", "W"]}.get(kind, ["a"])
        if bit == B:
            mid = ["b"]
        path = [u, *mid, v]
        paths[bit] = list(zip(path, path[1:]))
        for i, j in paths[bit]:
            add(i, j, 2 if bit == J and "P" in (i, j) else 1)
    add("P", "W", None)
    soft = [("Z", "b")]
    soft += [("Z", "W"), ("W", "a")] if kind == "W-A" else [("Z", "a")]
    soft += [("n", "W"), ("W", "Z")] if kind == "W-N" else [("n", "Z")]
    for u, v in soft:
        add(u, v, 2)
    incidence = Counter(v for edge in edges for v in edge)
    assert len(incidence) == 12 and len(edges) == 17
    roots = {node(t, HARD) for t in "LR"}
    assert all(deg == (2 if v in roots else 3) for v, deg in incidence.items())
    return fixed, edges, paths, soft


def cut(g, flag):
    """Keep each hard crossing unique and each induced side connected."""
    fixed, edges, paths, soft = g
    colors = dict(fixed, Z=flag[0], a=flag[2], b=flag[3])
    assert fixed["n"] == flag[1]
    crossing = {e for e in edges if colors[e[0]] != colors[e[1]]}
    cross = [("P", "W")]
    for bit in (H, A, B, J):
        p = [e for e in paths[bit] if e in crossing]
        if len(p) != 1 or colors[p[0][0]] != L:
            return
        cross.extend(p)
    cross.extend(e for e in soft if e in crossing)
    if set(cross) != crossing:
        return
    sides = []
    for t in "LR":
        points = {i for i, col in colors.items() if col == t}
        root = t + str(HARD)
        internal = [(i, j, -d) for (i, j), d in edges.items() if i in points and j in points]
        seen = {root}
        for _ in internal:
            for i, j, _ in internal:
                if i in seen or j in seen:
                    seen.update((i, j))
        if seen != points:
            return
        at = [i if i in points else j for i, j in cross]
        sides.append((root, points, internal, at))
    return sides, [0, 0] + [1] * (len(cross) - 4), cross


def mass_order(mask):
    bits = [1 << i for i in range(7) if mask >> i & 1]
    return min(
        int(bool(i & SOFT)) + int(bool(j & SOFT)) + int(not ((i | j) & (A | B | X | Y)))
        for i, j in combinations(bits, 2)
    )


def tree_masks(sides):
    result = []
    for root, points, edges, at in sides:
        links = defaultdict(list)
        for u, v, d in edges:
            links[u].append((v, d))
            links[v].append((u, d))
        leaves = defaultdict(int)
        for v, label in zip(at, (S, H, A, B, J, X, Y)):
            leaves[v] |= label
        masks = []

        def visit(v, prev):
            m = leaves[v]
            for w, d in links[v]:
                if w != prev:
                    a = visit(w, v)
                    assert not (m & a) and d == -mass_order(a), (v, w, a, d)
                    masks.append(a)
                    m |= a
            return m

        assert len(edges) == len(points) - 1 and visit(root, None) == ALL
        assert len(set(masks)) == len(masks) == 5
        result.append(tuple(sorted(masks)))
    l, r = result
    assert S | J in l and S | J not in r
    return l, r


def transpose_pair(pair, i, j):
    def swap(m):
        return m ^ (i | j) if bool(m & i) != bool(m & j) else m

    return tuple(tuple(sorted(swap(m) for m in t)) for t in pair)


def variants(pair, kind):
    for p in (pair, transpose_pair(pair, X, Y)):
        yield p
        if kind != "W-N":
            yield transpose_pair(p, A, B)


def normalize(row):
    tag, a, b = row[0], row[1:6], row[6:11]
    assert tag in (6, 76) and row[11:] == [0, 0, 1, 1, 1, 1]
    pair = (tuple(sorted(a)), tuple(sorted(b)))
    if tag == 6:
        pair = transpose_pair(pair, S, H)
    l, r = pair
    return (l, r) if S | J in l else (r, l)


class Val:
    """Tropical order for subtraction-free elimination. Literal 0 is absent."""

    def __init__(self, x):
        self.v = x

    def __add__(self, other):
        return self if not other or self.v <= other.v else other

    __radd__ = __add__

    def __mul__(self, other):
        return Val(self.v + other.v) if other else 0

    __rmul__ = __mul__

    def __truediv__(self, other):
        return Val(self.v - other.v)


def values(sides, c, w=1):
    one = Val(0)
    n = len(c) + 2
    U = one
    y = [[0] * n for _ in range(n)]
    r = list(map(Val, c))
    marks = []
    for s, points, edges, at in sides:
        links = [(i, j, Val(a)) for i, j, a in edges]
        # Duplicate the crossings to read the diagonal of the Green kernel.
        u, v = external(one, [(s, points, links, at + at)], 2 * n)
        U = U * u
        marks.append(tuple(-sum((t * v[i][j + 2] for j, t in enumerate(r)), one).v for i in (0, 1)))
        for i in range(n):
            for j in range(n):
                y[i][j] += v[i][j + n]
    spectral = [
        u.v - sum((t * y[i + 2][j + 2] for j, t in enumerate(r)), one).v for i, u in enumerate(r)
    ]
    conn = {(i, j): u * r[j] * y[i + 2][j + 2] for i, u in enumerate(r) for j in range(i + 1, len(r))}
    sources = [[u * y[0][i + 2], u * y[1][i + 2]] for i, u in enumerate(r)]
    t1, t2 = [sum((q[i] for q in sources), one) for i in (0, 1)]
    total = sum(r)
    det, G = network(one, list(r), conn, sources)
    D = Val(det.v - sum(c))
    W = D * (y[0][1] + G[0][1])
    K = D * t1 * t2 + Val(w) * total * W
    return (total.v, U.v, D.v, K.v, t1.v, t2.v, W.v), tuple(marks), tuple(spectral)


def perturb(sides, step):
    # Only used when P and W each have exactly one uncut incident edge.
    changed = []
    for s, points, edges, at in sides:
        new = []
        for i, j, a in edges:
            hit = int(i in ("P", "W") or j in ("P", "W"))
            new.append((i, j, 10 * a + hit * step))
        assert sum(u[2] != 10 * v[2] for u, v in zip(new, edges)) == 1
        changed.append((s, points, new, at))
    return changed


def side_key(side):
    # Renumber vertices locally, then put j last in shab[x]j.
    root, points, edges, at = side
    labels = {s: i for i, s in enumerate([root, *sorted(points - {root})])}
    links = sorted((min(labels[i], labels[j]), max(labels[i], labels[j]), -v) for i, j, v in edges)
    order = at[:4] + at[5:] + [at[4]]
    return (
        0,
        (1 << len(points)) - 1,
        tuple(e[:2] for e in links),
        tuple(labels[x] for x in order),
        tuple(e[2] for e in links),
    )


def compute(base=RESULTS):
    data = read_result("tree_fibre.json.gz", base)["7"]
    profiles, matches = data["profiles"], data["matches"]
    assert len(profiles) == 164 and len(matches) == 13500
    lam = [[int(i != j and i in (0, 1, 6) and j in (0, 1, 6)) for j in range(7)] for i in range(7)]
    by_tag = {}
    assert set(row[0] for row in matches) == {6, 76}
    for tag, first in ((6, 0), (76, 1)):
        assert profiles[tag] == [[first, 1 - first, 0, 0, 1, 1, 0], lam]
        by_tag[tag] = Counter(normalize(row) for row in matches if row[0] == tag)
    generated = Counter()
    canonical, raw, skipped = Counter(), Counter(), Counter()
    census, flags = Counter(), defaultdict(set)
    side_pool, virtual = {}, {"5": [], "6": []}
    route_count = 0
    for t in templates():
        kind, place, ns, l, r = t
        g = graph(t)
        route_count += 1
        for z, a, b in product("LR", repeat=3):
            flag = z + ns + a + b
            result = cut(g, flag)
            if result is None:
                continue
            sides, c, cross = result
            n = len(cross)
            m = n - 5
            assert m in (0, 1, 2)
            expected = (0, -2 * (2 - m), -m, -m - 1, -1, 0, -m - 2)
            orders, marks, spectral = values(sides, c)
            assert orders == expected and marks == ((1, 0), (1, 0))
            assert spectral == tuple(g[1][e] for e in cross[2:]) == (1, 1, 2) + (2,) * m
            chk = test_direction(sides, c, 5)
            if (kind == "D-" and a == L) or (kind == "W-N" and z == L):
                # Exact line segment preserving all positive Newton faces.
                assert chk["rank"] == 13 and chk["dim"] == 15
                port = next(i for i, edge in enumerate(cross[2:]) if "W" in edge)
                for step in (-1, 1):
                    q, _, spec = values(perturb(sides, step), [10 * v for v in c], 10)
                    assert q == tuple(10 * x + step * y for x, y in zip(orders, (0, 0, 0, 1, 1, 0, 1)))
                    # Adding the spectral diagonal at W would split this face.
                    assert spec[port] == 10 * spectral[port] + max(0, -step)
                skipped[kind, n] += 1
                continue
            assert chk == dict(
                dim=15, rank=14, corank=1, slope=8, mD=-m, mU=-2 * (2 - m), mK=-m - 1, tie=True
            ), (t, flag, chk)
            weight = 2 * (1 if kind == "W-N" else 2) * (2 if m == 2 else 1)
            flags[kind, ns, n].add(flag)
            census[kind, ns, place, n, flag] += 1
            canonical[kind, n] += 1
            raw[kind, n] += weight
            if n == 7:
                generated.update(variants(tree_masks(sides), kind))
            else:
                ids = [side_pool.setdefault(side_key(u), len(side_pool)) for u in sides]
                virtual[str(n)].append([*t, flag, *ids, weight])
    assert route_count == 1080
    assert len(generated) == 6750 and set(generated.values()) == {1}
    assert by_tag[6] == by_tag[76] == generated
    assert all(shape(item[:4]) is not None for item in side_pool)
    assert set(census.values()) == {45}
    for (kind, ns, n), words in flags.items():
        assert all(census[kind, ns, place, n, w] == 45 for place in "hjN" for w in words)

    def table(counts):
        return {kind: {str(n): counts[kind, n] for n in (5, 6, 7)} for kind in KINDS}

    sums = {str(n): sum(raw[k, n] for k in KINDS) for n in (5, 6, 7)}
    assert sums == {"5": 1890, "6": 6210, "7": 13500}
    return dict(
        input_digest=digest(data),
        profiles=len(profiles),
        matches=len(matches),
        marked_profiles=[6, 76],
        normalized_digest=digest(sorted(generated)),
        templates=route_count,
        normalized=table(canonical),
        raw=table(raw),
        totals=sums,
        non_extreme=table(skipped),
        non_extreme_rank=13,
        spectral_kinks=sum(skipped.values()),
        prime=prime,
        rank=14,
        dim=15,
        slope=8,
        flags={
            k: {s: {str(n): sorted(flags[k, s, n]) for n in (5, 6, 7)} for s in "LR"} for k in KINDS
        },
        side_fields=["root", "vertices_bitset", "edges", "at", "d"],
        terminals={"5": "shabj", "6": "shabxj"},
        virtual_fields=[
            "kind",
            "place",
            "ns",
            "left_core",
            "right_core",
            "flag",
            "left_index",
            "right_index",
            "raw",
        ],
        side_pool=list(side_pool),
        virtual=virtual,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    args = parser.parse_args()
    report = compute(args.out)
    save_result("tree_routes.json", report, args.out)
    print(report["totals"], len(report["side_pool"]), digest(report))
