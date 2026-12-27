"""Exact finite checks of the sixth-order double-soft hard endpoints, section 47.

The 405 cases distinguish the two hard trees, the parent attachment and
the number of measured endpoints on the two pure soft arms. D orderings
and the exchange of the recoil arms have the same endpoint counts.
"""

import argparse
from collections import Counter, defaultdict
from itertools import combinations, product
from pathlib import Path

from common import RESULTS, digest, save_result

J, K, A, B = 1, 2, 4, 8
N, AB, ALL = J | K, A | B, J | K | A | B
AXES = tuple(axis for axis in product((0, 1), repeat=3) if any(axis))
ROOTS = (("L", ALL), ("R", ALL))


def trees():
    """A rooted trivalent four-leaf tree has two compatible proper clusters."""
    masks = [m for m in range(1, ALL) if m.bit_count() >= 2]
    pairs = [(m, n) for m, n in combinations(masks, 2) if m & n in (0, m, n)]
    assert len(pairs) == 15 and sum(N in pair for pair in pairs) == 3
    return pairs


def parent(tree, mask):
    return min((m for m in (*tree, ALL) if m != mask and m & mask == mask), key=int.bit_count)


def graph(left, right, place, w):
    """One representative for each counting problem, before cut assignments."""
    edges = []
    recoil = {"S", "UA", "UB", "W", "Z"}

    def connect(points, kind, mask=0):
        edges.extend((a, b, kind, mask) for a, b in zip(points, points[1:]))

    for side, tree in (("L", left), ("R", right)):
        for mask in tree:
            mid = ["UN"] if side == "L" and mask == N and place == "N" else []
            connect([(side, parent(tree, mask)), *mid, (side, mask)], "tree", mask)
            if mask == AB:
                recoil.add((side, mask))

    for mask, mark in ((J, "P"), (K, "Q"), (A, "W"), (B, "Z")):
        if mask in (J, K):
            child = "j" if mask == J else "k"
            mids = (["UN"] if place == child else []) + [mark]
        else:
            attach = "UA" if mask == A else "UB"
            soft = w >= (1 if mask == A else 2)
            mids = [attach] if soft else [mark, attach]
            connect(["S", *([mark] if soft else []), attach], "soft")
        connect([("L", parent(left, mask)), *mids, ("R", parent(right, mask))], "path", mask)
    connect(["S", "UN"], "soft")
    connect(["P", "W"], "tag")
    connect(["Q", "Z"], "tag")

    degrees = Counter(x for a, b, _, _ in edges for x in (a, b))
    assert len(edges) == 20 and len(degrees) == 14
    assert all(deg == (2 if x in ROOTS else 3) for x, deg in degrees.items())
    assert sum(kind == "soft" for _, _, kind, _ in edges) == 3 + w
    # Each recoil path has exactly one cut hard line.
    assert sum(kind == "path" and bool(mask & AB) for _, _, kind, mask in edges) - 2 == 4 - w
    return edges, recoil


def boundary_check(edges, recoil, n_ab):
    """Check the boost boundary and even fermion degree by a spanning tree."""
    adj = defaultdict(list)
    boundary = 0
    for i, (a, b, _, mask) in enumerate(edges):
        adj[a].append((i, b))
        adj[b].append((i, a))
        if a in recoil or b in recoil:
            assert mask in (0, A, B, AB)
        if (a in recoil) != (b in recoil):
            boundary |= 1 << i
    assert len(recoil) == 5 + n_ab and boundary.bit_count() == 7 - n_ab
    assert any(boundary & (1 << i) for i, _ in adj[ROOTS[0]])
    root_masks = [sum(1 << i for i, _ in adj[root]) for root in ROOTS]

    # Assign a bit mask to each tree path from the left root. Each non-tree
    # edge, XOR its two paths, gives one independent even subgraph.
    queue = [ROOTS[0]]
    paths = {ROOTS[0]: 0}
    tree = set()
    for u in queue:
        for i, v in adj[u]:
            if v not in paths:
                queue.append(v)
                tree.add(i)
                paths[v] = paths[u] ^ (1 << i)
    assert len(paths) == len(adj)
    spans = [0]
    for i, (a, b, _, _) in enumerate(edges):
        if i not in tree:
            cycle = paths[a] ^ paths[b] ^ (1 << i)
            spans += [x ^ cycle for x in spans]
    assert len(spans) == len(set(spans)) == 128
    counts = Counter(
        (x & boundary).bit_count() for x in spans if all(x & mask == mask for mask in root_masks)
    )
    assert counts and all(f >= 2 and f % 2 == 0 for f in counts)
    return counts


def virtuality(mask, p, q, d):
    if mask == N:
        return p + q
    terms = [value for flag, value in ((J, p), (K, q), (AB, d)) if mask & flag == flag]
    return min(terms)


def analyse(left, right, place, w):
    edges, recoil = graph(left, right, place, w)
    n_ab = (left + right).count(AB)
    n_jk = (left + right).count(N)
    boundary_counts = boundary_check(edges, recoil, n_ab)
    rows = {}
    for axis in AXES:
        p, q, d = axis
        v, m = max(p, q), min(p, q)
        phi = {"j": p, "k": q, "N": m}[place]
        tree_cost = [sum(virtuality(t, p, q, d) for t in tree) for tree in (left, right)]
        if p + q == 1:
            assert max(tree_cost) <= 1 + d
        if p + q == 2:
            assert all(cost <= 2 + int(N in tree) for cost, tree in zip(tree_cost, (left, right)))
        total = sum(tree_cost)
        # (integer, b, zeta_1+zeta_2), obtained from the separate measures.
        terms = [
            (2 * (p + q) + d, 2 * (p + q) + d, 0),
            (6 * (v + d), 4 * (v + d), v + d),
            (8 * v + 4 * d, 4 * v + 2 * d, 0),
            (-(3 + w) * (2 * v + d), 0, 0),
            (-(6 - w) * (v + d) - p - q, 0, 0),
            (-v - phi - total, 0, 0),
        ]
        scalar, slope, shift = map(sum, zip(*terms))
        assert scalar == p + q + 2 * d + (1 - w) * v - phi - total
        assert (slope, shift) == (2 * (p + q) + 8 * v + 7 * d, v + d)
        if v:
            incidence = defaultdict(list)
            for a, b, kind, mask in edges:
                if kind == "soft":
                    grade = v
                elif kind == "tag":
                    grade = v + d
                else:
                    grade = min(value for flag, value in ((J, p), (K, q), (AB, 0)) if mask & flag)
                incidence[a].append(grade)
                incidence[b].append(grade)
            numerator = sum(min(x) for x in incidence.values())
            assert numerator == (1 + w) * v + p + q + phi + n_jk * m
            lower = scalar + numerator
            assert lower == 2 * (p + q) + 2 * d + 2 * v + n_jk * m - total
        else:
            assert total == n_ab
            twice = 2 * scalar + len(recoil) - (7 - n_ab) + min(boundary_counts)
            assert twice == 2 + min(boundary_counts) and twice % 2 == 0
            lower = twice // 2
        assert lower >= 2
        rows[axis] = (slope, shift, lower)
    return rows, boundary_counts


def compute():
    hard = trees()
    by_axis = {key: Counter() for key in AXES}
    assignments = Counter()
    cases = 0
    valid_left = [tree for tree in hard if N in tree]
    for left, right, place, w in product(valid_left, hard, ("j", "k", "N"), range(3)):
        rows, boundary_counts = analyse(left, right, place, w)
        for axis, row in rows.items():
            by_axis[axis][row] += 1
        assignments.update(boundary_counts)
        cases += 1
    assert cases == 405
    summary = {}
    for axis, data in by_axis.items():
        assert len({k[:2] for k in data}) == 1 and sum(data.values()) == cases
        slope, shift, lower = min(data)
        assert lower == (4 if all(axis) else 2)
        summary["".join(map(str, axis))] = {
            "parameter": [slope, shift],
            "lowest_integer_power": lower,
            "counts": [[power, n] for (_, _, power), n in sorted(data.items())],
        }
    return {
        "axes": "J,K,T",
        "parameter": "b,zeta_1+zeta_2",
        "left_trees": 3,
        "right_trees": 15,
        "parent_positions": ["j", "k", "N"],
        "pure_soft_insertions": [0, 1, 2],
        "cases": cases,
        "tests": cases * len(AXES),
        "boundary_fermions": [[f, n] for f, n in sorted(assignments.items())],
        "summary": summary,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    args = parser.parse_args()
    data = compute()
    save_result("hard_six.json", data, args.out)
    print(data, digest(data))
