"""Four additional double-soft geometries of section 56, hard axes only.

Build the ordered incidence graphs (including both positions of the shared
collinear side).  Check degrees, fermion parity, the recoil-block boundary,
and the seven hard valuations.  No angular or soft shape integral is evaluated.
"""

import argparse
from collections import Counter, defaultdict
from itertools import product
from pathlib import Path

from common import RESULTS, digest, save_result
from hard_six import A, AB, ALL, AXES, B, J, K, N, ROOTS, parent, trees, virtuality

KINDS = ("remote_fusion", "collinear_fusion", "near_remote", "near_bridge")
SITES = ("A+", "A-", "B+", "B-", "WN", "WA", "WB")


def build(left, right, place, kind, site, side):
    """The repeated collinear leg is j.  Side is its insertion side."""
    edges = []
    block = {"S", "UA", "UB", "W"}

    def chain(nodes, mode, mask=0):
        edges.extend((a, b, mode, mask) for a, b in zip(nodes, nodes[1:]))

    for key, tree in (("L", left), ("R", right)):
        for mask in tree:
            mid = ["UN"] if key == "L" and mask == N and place == "N" else []
            chain([(key, parent(tree, mask)), *mid, (key, mask)], "tree", mask)
            if mask == AB:
                block.add((key, mask))

    for arm, mask in (("A", A), ("B", B), ("N", N)):
        leaf = "U" + arm
        chain(["S", *(["W"] if site == "W" + arm else []), leaf], "soft")
        if mask != N:
            mids = [leaf]
            if site == arm + "+":
                mids.insert(0, "W")
            if site == arm + "-":
                mids.append("W")
            chain([("L", parent(left, mask)), *mids, ("R", parent(right, mask))],
                  "path", mask)

    if kind == "remote_fusion":
        j_mids = ["P"]
        chain(["P", "M", "Q"], "tag")
        chain(["M", "W"], "pair")
    elif kind == "collinear_fusion":
        j_mids = ["P"]
        chain(["P", "M"], "pair")
        chain(["Q", "M", "W"], "tag")
    else:
        near_first = kind == "near_remote"
        j_mids = ["Pf", "Pb"] if near_first else ["Pb", "Pf"]
        if side == "L":
            j_mids.reverse()
        chain(["Pf", "W"], "tag")
        chain(["Pb", "Q"], "tag")
    for mask, name, mids in ((J, "j", j_mids), (K, "k", ["Q"])):
        prefix = ["UN"] if place == name else []
        chain([("L", parent(left, mask)), *prefix, *mids, ("R", parent(right, mask))],
              "path", mask)
    degree = Counter(x for a, b, _, _ in edges for x in (a, b))
    assert len(edges) == 20 and len(degree) == 14
    assert all(n == (2 if x in ROOTS else 3) for x, n in degree.items())
    return edges, block


def check_boundary(edges, block, r_ab, fusion):
    adj = defaultdict(list)
    boundary = inner = 0
    for i, (a, b, mode, mask) in enumerate(edges):
        adj[a].append((i, b))
        adj[b].append((i, a))
        if (a in block) != (b in block):
            boundary |= 1 << i
        if a in block and b in block:
            inner += 1
        if a in block or b in block:
            assert mask in (0, A, B, AB)
    assert (len(block), inner, boundary.bit_count()) == (4 + r_ab, 3 + 2 * r_ab, 6 - r_ab)
    roots = [sum(1 << i for i, _ in adj[x]) for x in ROOTS]
    assert roots[0] & boundary
    if fusion:
        joint = sum(1 << i for i, _ in adj["M"])
        assert joint.bit_count() == 3 and (joint & boundary).bit_count() == 1
    # Enumerate the even subgraphs from a fundamental cycle basis.
    queue = [ROOTS[0]]
    path = {queue[0]: 0}
    tree = set()
    for a in queue:
        for i, b in adj[a]:
            if b not in path:
                path[b] = path[a] ^ (1 << i)
                tree.add(i)
                queue.append(b)
    assert len(path) == len(adj)
    even = [0]
    for i, (a, b, _, _) in enumerate(edges):
        if i not in tree:
            cycle = path[a] ^ path[b] ^ (1 << i)
            even += [z ^ cycle for z in even]
    assert len(even) == len(set(even)) == 128
    counts = Counter()
    for z in even:
        if not all(z & r == r for r in roots):
            continue
        f = (z & boundary).bit_count()
        assert f >= 2 and f % 2 == 0
        if fusion and z & joint:
            assert (z & joint).bit_count() == 2 and z & joint & ~boundary
        counts[f] += 1
    assert counts
    return counts


def analyse(left, right, place, kind, site, side):
    edges, block = build(left, right, place, kind, site, side)
    n_jk = (left + right).count(N)
    n_ab = (left + right).count(AB)
    g = int(kind.endswith("_fusion"))
    w = int(site.startswith("W"))
    modes = Counter(t for _, _, t, _ in edges)
    paths = Counter(mask for _, _, t, mask in edges if t == "path")
    n_j = paths[J] - 1 - (place == "j")
    n_k = paths[K] - 1 - (place == "k")
    n_recoil = paths[A] + paths[B] - 2
    assert (n_j, n_k, n_recoil) == (2 - g, 1, 3 - w)
    assert (modes["soft"], modes["tag"], modes["pair"]) == (3 + w, 2, g)
    boundary = check_boundary(edges, block, n_ab, g)
    rows = {}
    for axis in AXES:
        p, q, d = axis
        v, m = max(p, q), min(p, q)
        phi = {"j": p, "k": q, "N": m}[place]
        h = sum(virtuality(u, p, q, d) for u in left + right)
        # Contributions to (integer, b, zeta_1+zeta_2), by source.
        terms = [
            (2 * (p + q) + d, 2 * (p + q) + d, 0),
            (6 * (v + d), 4 * (v + d), v + d),
            (8 * v + 4 * d, 4 * v + 2 * d, 0),
            (-modes["soft"] * (2 * v + d), 0, 0),
            (-modes["pair"] * 2 * (v + d), 0, 0),
            (-n_j * (p + v + d) - n_k * (q + v + d), 0, 0),
            (-n_recoil * (v + d), 0, 0),
            (-v - phi - h, 0, 0),
        ]
        scalar, slope, shift = map(sum, zip(*terms))
        assert scalar == g * p + q + (2 - g) * d + (1 - w - g) * v - phi - h
        assert (slope, shift) == (2 * (p + q) + 8 * v + 7 * d, v + d)
        assert slope - 4 * shift > 0
        if v:
            grades = defaultdict(list)
            for a, b, mode, mask in edges:
                if mode == "soft":
                    grade = v
                elif mode in ("tag", "pair"):
                    grade = v + d
                else:
                    grade = min(z for flag, z in ((J, p), (K, q), (AB, 0)) if mask & flag)
                grades[a].append(grade)
                grades[b].append(grade)
            numerator = sum(min(row) for row in grades.values())
            assert numerator == (1 + w) * v + (2 - g) * p + q + phi + n_jk * m + g * (v + d)
            lower = scalar + numerator
            assert lower == 2 * (p + q) + 2 * d + 2 * v + n_jk * m - h
        else:
            assert h == n_ab
            twice = 2 * (scalar + g) + len(block) - (6 - n_ab) + min(boundary)
            assert twice == 2 + min(boundary) and twice % 2 == 0
            lower = twice // 2
        assert lower >= (4 if all(axis) else 2)
        rows[axis] = (slope, shift, lower)
    return rows, boundary


def compute():
    hard = trees()
    left_set = [tree for tree in hard if N in tree]
    summaries = {axis: Counter() for axis in AXES}
    cases = 0
    assignments = Counter()
    for args in product(left_set, hard, ("j", "k", "N"), KINDS, SITES, ("L", "R")):
        rows, boundary = analyse(*args)
        assignments.update(boundary)
        for axis, weight in rows.items():
            summaries[axis][weight] += 1
        cases += 1
    assert cases == 7560
    summary = {}
    for axis, counts in summaries.items():
        assert len({key[:2] for key in counts}) == 1 and sum(counts.values()) == cases
        slope, shift, lower = min(counts)
        assert lower == (4 if all(axis) else 2)
        summary["".join(map(str, axis))] = {
            "parameter": [slope, shift],
            "slope_at_both_special_weights": slope - 4 * shift,
            "lowest_integer_power": lower,
            "counts": [[power, n] for (_, _, power), n in sorted(counts.items())],
        }
    return {
        "axes": "J,K,T",
        "parameter": "b,zeta_1+zeta_2",
        "kinds": list(KINDS),
        "sites": list(SITES),
        "parent_positions": ["j", "k", "N"],
        "collinear_insertion_side": ["L", "R"],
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
    save_result("hard_extra.json", data, args.out)
    print(data, digest(data))
