"""Resolve the m=14 double trees into three-arm graphs and check their cuts.

Run serially. Shapes are generated from the six-leg remainders and then
compared to the eight-leg double-tree and seven-leg single-ring lists.
The six-leg double-virtual cuts are predictions of the reconstruction.
"""

import argparse
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, product
from pathlib import Path

import numpy as np
from common import RESULTS, digest, freeze, read_result, save_result
from trees8 import recover, read_profiles, slope, split
from tree_routes import parent, transpose_pair, values, test_direction
from double_routes import forest_tables
import witness5 as w5

H, S, A, B, R, X, Y, J = BITS = tuple(1 << i for i in range(8))
CORE = 255 ^ X ^ Y
SJ, ASR, HSJR = S | J, A | S | R, H | S | J | R
HOSTS = {S: "s", J: "j", SJ: "sj"}
ENERGIES = [0, 1, 0, 0, 1, 2, 2, 0]
LAB = [[int(i != j and i in (0, 1, 7) and j in (0, 1, 7))
        for i in range(8)] for j in range(8)]


@lru_cache(None)
def order(mask):
    return min(ENERGIES[i] + ENERGIES[j] + LAB[i][j]
               for i, j in combinations(range(8), 2) if mask >> i & mask >> j & 1)


def templates():
    # The N side is always put on the left, the unmeasured arm on B.
    left = [tuple(sorted((SJ, HSJR, i, j)))
            for i in (H | R, H | SJ, R | SJ)
            for j in (A | B, HSJR | A, HSJR | B)]
    blocks = (H, J, B, ASR)
    unions = [sum(u) for k in (2, 3) for u in combinations(blocks, k)]
    right = [tuple(sorted((ASR, v, i, j)))
             for v in (A | S, A | R, S | R)
             for i, j in combinations(unions, 2) if i & j in (0, i, j)]
    assert len(left) == 9 and len(right) == 45
    return product(HOSTS, left, right)


def graph(host, left, right):
    fixed = {"N": "L"}
    edges = {}

    def add(a, b, d):
        assert a != b and (a, b) not in edges and (b, a) not in edges
        edges[a, b] = d

    def end(side, bit):
        return side + str(parent(left if side == "L" else right, bit, CORE))

    for side, tree in (("L", left), ("R", right)):
        for mask in (*tree, CORE):
            fixed[side + str(mask)] = side
        for mask in tree:
            l, r = end(side, mask), side + str(mask)
            if side == "L" and mask == host:
                assert host == SJ
                add(l, "N", 2)
                add("N", r, 2)
            else:
                add(l, r, order(mask))
    paths = []
    for bit in (S, H, A, B, R, J):
        l, r = end("L", bit), end("R", bit)
        if bit == host:
            add(l, "N", 3 if host == S else 2)
            l = "N"
        if bit in (B, R):
            mid = "b" if bit == B else "r"
            d = 2 if bit == B else 3
            add(l, mid, d)
            add(mid, r, d)
            paths.append([(l, mid), (mid, r)])
        else:
            add(l, r, None)
            paths.append([(l, r)])
    soft = [("N", "W"), ("W", "b"), ("W", "r")]
    for e in soft:
        add(*e, 4)
    degrees = Counter(u for e in edges for u in e)
    assert len(edges) == 20 and len(degrees) == 14
    assert all(k == (2 if p in ("L159", "R159") else 3) for p, k in degrees.items())
    return fixed, edges, paths, soft


def cuts(g):
    fixed, edges, paths, soft = g
    for v in product("LR", repeat=3):
        flag = "".join(v)
        color = dict(fixed, **dict(zip(("W", "b", "r"), v)))
        cross = [e for line in paths for e in line if color[e[0]] != color[e[1]]]
        assert len(cross) == 6 and all(color[e[0]] == "L" for e in cross)
        cross.extend(e for e in soft if color[e[0]] != color[e[1]])
        assert set(cross) == {e for e in edges if color[e[0]] != color[e[1]]}
        sides = []
        for side in "LR":
            root = side + str(CORE)
            points = {p for p in color if color[p] == side}
            internal = [(a, b, -d) for (a, b), d in edges.items() if a in points and b in points]
            seen = {root}
            for _ in internal:
                for a, b, _ in internal:
                    if a in seen or b in seen:
                        seen.update((a, b))
            if seen != points:
                assert flag == "RLL"
                break
            at = [a if a in points else b for a, b in cross]
            sides.append((root, points, internal, at))
        if len(sides) == 2:
            yield flag, sides, [0, 0, 1, 1] + [2] * (len(cross) - 6)


def real_masks(sides):
    pair = []
    for root, vertices, edges, at in sides:
        assert len(edges) == len(vertices) - 1
        leaves = Counter()
        for a, b in zip(at, (S, H, A, B, R, J, X, Y)):
            leaves[a] |= b
        tree = []

        def visit(node, prev):
            m = leaves[node]
            for i, j, q in edges:
                if node not in (i, j) or prev in (i, j):
                    continue
                mask = visit(j if node == i else i, node)
                assert mask & m == 0 and q == -order(mask), (mask, q, tree)
                m |= mask
                tree.append(mask)
            return m

        assert visit(root, None) == 255 and len(tree) == 6
        pair.append(tuple(sorted(tree)))
    return tuple(pair)


def variants(pair):
    for tag in (52, 1019):
        p = transpose_pair(pair, H, S) if tag == 1019 else pair
        for q in (p, transpose_pair(p, A, B)):
            for z in (q, transpose_pair(q, X, Y)):
                yield (tag, *sorted(z))


def source(base):
    profiles = read_profiles(8, base)
    data = read_result("trees8.json.gz", base)["8"]
    assert data["profiles_digest"] == digest(profiles)
    assert data["match_digest"] == digest(data["matches"])
    records = [r for r in data["matches"] if slope(profiles[r[0]])[0] == 14]
    assert Counter(r[0] for r in records) == {52: 48, 1019: 48}
    assert profiles[52] == [ENERGIES, LAB]
    assert profiles[1019] == [[1, 0, *ENERGIES[2:]], LAB]
    for rec in records:
        assert split(rec)[4:6] == ([0, 0, 1, 2, 2, 1], 1)
    check = Counter((records[j][0], tuple(m[:6]), tuple(m[6:]))
                    for j, *m in recover(records, profiles))
    assert len(check) == 29160 and set(check.values()) == {1}
    return records, check

def anchored(sides, c, y):
    """Check the first-layer Laplace change of variables, including the z^2 layer."""
    n = len(y)
    assert c == [0, 0, 1, 1] + [2] * (n - 6)
    assert y[2][3] <= 0 and y[0][1] <= 1
    assert y[0][5] == 2 and y[1][5] == 1
    assert all(y[i][j] <= i0 + c[j-2] for i, i0 in ((0, 1), (1, 0))
               for j in range(2, n))
    assert all(y[5][j] <= c[j-2] for j in range(2, n) if j != 5)
    soft = set(range(4, n)) - {5}
    assert all(y[i][j] <= c[i-2]+c[j-2] for i in soft for j in range(2, n) if j != 5)
    seen = {2, 3}
    for _ in soft:
        seen.update(i for i in soft - seen if any(y[i][j] == c[i-2]+c[j-2] for j in seen))
    assert soft <= seen
    # The subgraph left after removal of all deep virtual lines is a forest.
    for root, points, edges, at in sides:
        comp = {v: v for v in points}
        for v, w, d in edges:
            if d == -4:
                continue
            u, z = comp[v], comp[w]
            assert u != z
            for p in points:
                if comp[p] == z:
                    comp[p] = u


@lru_cache(None)
def support(y):
    """Exponent vectors of the active spectator monomials, in (35.3) order."""
    m = len(y) - 2
    c = (0, 0, 1, 1) + (2,) * (m-4)
    unit = tuple(tuple(int(i == j) for j in range(m)) for i in range(m))
    T = []
    for row, level in enumerate((1, 0)):
        terms = [(0, (0,) * m)] + [(y[row][i+2] - c[i], unit[i]) for i in range(m)]
        assert max(v for v, mask in terms) == level
        T.append(tuple(sorted({mask for v, mask in terms if v == level})))
    cost = np.array([y[i+2][j+2] - c[j] for i in range(m) for j in range(m)] + [0],
                    dtype=np.int32)
    edge, fd, (idx, row, col), fw = forest_tables(m)
    D = sum(cost[t] for t in edge)
    W = (D[idx] + np.array(y[1][2:])[row] + np.array(y[0][2:])[col] - np.array(c)[row])
    assert D.max() == 1 + 2*(m-4) and y[0][1] < 2 and W.max() == D.max() + 2
    return (unit[:2], *T,
            tuple(sorted({fd[i] for i in np.flatnonzero(D == D.max())})),
            tuple(sorted({fw[i] for i in np.flatnonzero(W == W.max())})))


def reduce_side(side, bits, profile):
    """Remove each bridge, then read the unique ring from its source vertex."""
    from ring7 import theta

    root, points, edges, at = side
    labels = Counter()
    links = {v: [] for v in points}
    for p, bit in zip(at, bits, strict=True):
        labels[p] |= bit
    for i, (a, b, _) in enumerate(edges):
        links[a].append((b, i))
        links[b].append((a, i))

    def component(start, ban):
        stack = [start]
        seen = {start}
        while stack:
            for node, j in links[stack.pop()]:
                if j not in ban and node not in seen:
                    seen.add(node)
                    stack.append(node)
        return seen

    tree = []
    loop = set()
    for j, (_, _, d) in enumerate(edges):
        far = points - component(root, {j})
        if not far:
            loop.add(j)
            continue
        mask = sum(labels[p] for p in far)
        assert mask.bit_count() >= 2 and theta(profile, mask) == -d
        tree.append(mask)
    if not loop:
        assert len(tree) == 5
        return tuple(sorted(tree)), (), ()
    vertices = {p for i in loop for p in edges[i][:2]}
    start, = vertices & component(root, loop)
    cur = start
    groups, orders = [], []
    unused = loop.copy()
    while unused:
        node, i = min((v, k) for v, k in links[cur] if k in unused)
        unused.remove(i)
        orders.append(-edges[i][2])
        cur = node
        if node != start:
            groups.append(sum(labels[p] for p in component(node, loop)))
    assert cur == start and len(groups) + len(tree) == 7 and min(groups) > 0
    if groups[0] > groups[-1]:
        groups.reverse()
        orders.reverse()
    return tuple(sorted(tree)), tuple(groups), tuple(orders)


def ring_inputs(base):
    from ring7 import expand

    data = read_result("ring7.json.gz", base)
    expected = Counter()
    projected = []
    for i, top, c, count in data["summary"]["by_profile"]:
        if slope(data["profiles"][i])[0] + Fraction(top, data["profiles"][i][1][0][1]) == 14:
            projected.append((i, top, c, count))
    for tag, order01 in ((7, [0, 1]), (77, [1, 0])):
        assert data["profiles"][tag] == [order01 + [0, 0, 1, 2, 0],
                                         [z[:6] + z[7:] for z in LAB[:6] + LAB[7:]]]
        for tree, (bridges, groups, d), point in expand(data["blocks"][tag]):
            expected[(tag, tuple(tree), tuple(bridges), tuple(groups), tuple(d), tuple(point))] += 1
    assert len(expected) == 14580 and set(expected.values()) == {1}
    assert sorted(projected) == [(i, 4, [0, 0, 1, 2, 1, 1], 7290) for i in (7, 77)]
    return data["profiles"], expected


def ring_variants(sides, c, profiles):
    for tag, marks in ((7, [2, 1]), (77, [1, 2])):
        for ab in ([4, 8], [8, 4]):
            bits = marks + ab + [16, 64, 32]
            bare = [reduce_side(side, bits, profiles[tag]) for side in sides]
            (tree, none, _), (bridges, groups, d) = sorted(bare, key=lambda side: len(side[1]))
            assert not none and groups
            yield tag, tree, bridges, groups, d, (*c[:3], c[4], c[3], 1)


def certificates(keys, reference):
    proof, slacks, clears = [], [], []
    for i, k in enumerate(keys):
        if reference is not None:
            ref = reference["witnesses"][i]
            assert freeze(ref["supports"]) == k
            v = list(map(Fraction, ref["weights"]))
        else:
            v = w5.solve(k)
        assert v and len(v) == sum(map(len, k))
        totals = w5.verify(k, v)
        cr, cs, ch, cd, cw = totals
        m = len(k[0][0])
        slacks.extend((min(v), cr-cw, cr+cs-1, cr+ch-1))
        clears.append(m*cd+cs+ch+(m+1)*cw)
        proof.append(dict(supports=k, weights=list(map(str, v)), totals=list(map(str, totals))))
    assert min(slacks) > 0 and max(clears) < 12
    return proof, str(min(slacks)), str(max(clears))


def compute(base=RESULTS, reference=None):
    records, expected = source(base)
    profiles7, expected7 = ring_inputs(base)
    generated7 = Counter()
    generated = Counter()
    labels = []
    frequencies = Counter()
    seen = {}
    for group in templates():
        flags = []
        for word, sides, c in cuts(graph(*group)):
            u = len(c)-4
            assert u in (0, 1, 2)
            mD, mU = -1-2*u, -4*(2-u)
            val, endpoints, _ = values(sides, c)
            assert val == (0, mU, mD, mD-1, -1, 0, mD-2)
            assert endpoints == ((1, 0), (1, 0))
            check = test_direction(sides, c, 6)
            assert check == dict(dim=18, rank=17, corank=1, slope=14, mD=mD,
                                 mU=mU, mK=mD-1, tie=True), (group, word, check)
            if u == 2:
                generated.update(variants(real_masks(sides)))
            elif u == 1:
                generated7.update(ring_variants(sides, c, profiles7))
            y = w5.green(sides, c)
            anchored(sides, c, y)
            flags.append((word, seen.setdefault(y, len(seen))))
            frequencies[word] += 1
        assert [s for s, _ in flags] == ["LLL", "LLR", "LRL", "LRR", "RLR", "RRL", "RRR"]
        labels.append((*group, flags))
    assert len(labels) == 1215 and generated == expected
    assert generated7 == expected7
    ykeys = [support(y) for y in seen]
    keys = sorted(set(ykeys))
    idx = {key: i for i, key in enumerate(keys)}
    assert len(keys) == 411 and len(seen) == 520
    proof, slack, clear = certificates(keys, reference)
    return dict(
        inputs=len(records), input_digest=digest(records), tree_pairs=len(expected),
        ring_pairs=len(expected7), ring_digest=digest(sorted(expected7)),
        pair_digest=digest(sorted(expected)), templates=len(labels), labels=labels,
        cuts=dict(sorted(frequencies.items())), prime=1000003, dim=18, rank=17,
        green=list(seen), certificate_index=[idx[k] for k in ykeys],
        witnesses=proof, min_slack=slack, max_clear=clear,
        convention="H,S,A,B,R,X,Y,J = 1,2,4,8,16,32,64,128; sides N=L; flag W,b,r"
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    parser.add_argument("--check", action="store_true", help="Use saved rational weights without the LP solver.")
    args = parser.parse_args()
    name = "deep_y.json.gz"
    reference = read_result(name, args.out) if args.check else None
    report = compute(args.out, reference)
    if args.check:
        assert digest(report) == digest(reference)
    else:
        save_result(name, report, args.out)
    print({k: report[k] for k in ("tree_pairs", "ring_pairs", "cuts", "min_slack", "max_clear")}, digest(report))
