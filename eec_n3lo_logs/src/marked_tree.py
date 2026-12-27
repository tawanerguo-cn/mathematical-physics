"""A seven-particle marked-endpoint ray and its four local soft assignments.

The double-tree certificate uses unpruned polynomial supports. An independent
Dirichlet-network test also covers the two cuts that contain a virtual loop.
The four assignment tests are geometric, not a claim of integrated cancellation.
"""

import argparse
from collections import Counter
from itertools import combinations, product
from pathlib import Path

import numpy as np

from common import RESULTS, digest, freeze, read_result, save_result
from fan import fmpz_mat, grp, rawweights
from local_rank import Lead, external, prime, test_direction


LEGS = "12abxyj"
TERMINALS = dict(zip(LEGS, ("QW", "HY", "TW", "TX", "SV", "SX", "QY")))
# In the reference cut, the remaining edges are exactly these two rooted trees.
LEFT = {"LP": 1, "PQ": 2, "PH": 1, "HS": 2, "LT": 0}
RIGHT = {"RU": 0, "UV": 1, "VW": 1, "UX": 1, "RY": 1}
EDGES = list(TERMINALS.values()) + list(LEFT) + list(RIGHT)
VERTICES = set("".join(EDGES))
SPECTATOR = {"a": 0, "b": 0, "x": 1, "y": 1, "j": 1}
HAMILTON = "LPQWVSHYRUXT"
QUARK = "LPHYRUXT"


def cycle(path):
    assert len(set(path)) == len(path) and {"L", "R"} <= set(path)
    edges = {frozenset(e): e for e in EDGES}
    return [edges[frozenset((a, b))] for a, b in zip(path, path[1:] + path[:1])]


def bridges():
    incidence = Counter("".join(EDGES))
    assert len(EDGES) == 17 and len(VERTICES) == 12 and len(set(map(frozenset, EDGES))) == 17
    assert all(incidence[v] == (2 if v in "LR" else 3) for v in VERTICES)
    assert set(HAMILTON) == VERTICES
    tags = {}
    for path in (HAMILTON, QUARK):
        routed = cycle(path)
        tags[path] = [i for i, e in TERMINALS.items() if e in routed]
    assert tags[QUARK] == ["2", "b"]
    result = {}
    energy = {"1": 1, "2": 0, "a": 0, "b": 0, "x": 1, "y": 1, "j": 0}
    for side, edges in enumerate((LEFT, RIGHT)):
        root = "LR"[side]
        assert len(set("".join(edges))) == len(edges) + 1
        for e, d in edges.items():
            seen = {root}
            for _ in edges:
                for link in edges:
                    if link != e and seen.intersection(link):
                        seen.update(link)
            legs = [i for i, ends in TERMINALS.items() if ends[side] not in seen]
            mask = sum(1 << LEGS.index(i) for i in legs)
            # At the proposed physical interior point only 1,2,j are collinear.
            mass_order = min(
                energy[i] + energy[j] + int(i in "12j" and j in "12j") for i, j in combinations(legs, 2)
            )
            assert mass_order == d and 2 <= len(legs) < len(LEGS)
            result[e] = dict(mask=mask, legs="".join(legs), d=d)
    assert len({q["mask"] for q in result.values()}) == len(result)
    return tags, result


def original_fan(masks):
    powers = {q["mask"]: q["d"] for q in masks.values()}
    key = (tuple(sorted(powers)), (), ())
    P, has_w, groups = rawweights(7, key)
    assert has_w and groups == [[i] for i in range(2, 7)] and len(P) == 5
    # fan.py fixes r_j=1. Transport all bridge orders at the same time.
    gauge = SPECTATOR["j"]
    v = np.array(
        [SPECTATOR[i] - gauge for i in LEGS[2:-1]] + [gauge - powers[m] for m in key[0]], dtype=np.int64
    )
    minima, active, rows = [], [], []
    for p in P:
        degree = p @ v
        minima.append(int(degree.min()))
        f = p[degree == degree.min()]
        active.append(f)
        rows.extend([[0] + t for t in (f[1:] - f[:1]).tolist()])
    R, D, A, B, W = active
    mR, mD, mA, mB, mW = minima
    assert minima == [-1, -2, -1, 0, -3]
    assert mD + mA + mB == 1 + mR + mW
    rows.append([1] + (R[0] + W[0] - D[0] - A[0] - B[0]).tolist())
    vec = [1] + v.tolist()
    assert not (np.asarray(rows) @ vec).any()
    assert fmpz_mat(rows).rank() == len(vec) - 1 == 14
    # A nonzero square minor after deleting the angular coordinate certifies
    # that no continuous freedom remains at fixed angular order.
    minor = []
    for row in rows:
        if fmpz_mat(minor + [row[1:]]).rank() > len(minor):
            minor.append(row[1:])
    det = int(fmpz_mat(minor).det())
    assert len(minor) == 14 and det
    return dict(
        supports=["R", "D0", "A", "B", "W"],
        counts=list(map(len, P)),
        active=list(map(len, active)),
        minima=minima,
        coordinates=["w", "c_a", "c_b", "c_x", "c_y"] + [str(m) for m in key[0]],
        fixed_r="j",
        direction=vec,
        dimension=len(vec),
        rank=len(minor),
        minor_without_w=minor,
        determinant=det,
    )


def assignment(S, X):
    # The point V on branch a remains right. S is the Y centre, X is the
    # movable B attachment. Crossed edges always point from left to right.
    left = set("LPQHT") | {p for p, s in (("S", S), ("X", X)) if s == "L"}
    right = VERTICES - left
    soft = {"HS", "SV", "SX"}
    d = dict(LEFT, **RIGHT, SV=2, SX=2, TX=1)
    cross = ["QW", "HY", "TW", "TX" if X == "R" else "UX", "QY"]
    cross.extend(k for k in ["HS", "SV", "SX"] if len(left.intersection(k)) == 1)
    assert set(cross) == {k for k in EDGES if len(left.intersection(k)) == 1}
    c = [int(k == "QY" or k in soft) for k in cross[2:]]
    sides = []
    marked = {}
    for root, points in (("L", left), ("R", right)):
        internal = [(i, j, -d[i + j]) for i, j in EDGES if i in points and j in points]
        at = [next(iter(points.intersection(e))) for e in cross]
        side = (root, points, internal, at)
        sides.append(side)

        def lead(n):
            return Lead(n, 1, np.zeros(0, dtype=np.int64), np.zeros((0, 0), dtype=np.int64))

        _, y = external(
            lead(0), [(root, points, [(a, b, lead(h)) for a, b, h in internal], at)], len(cross)
        )
        marked[root] = [
            -sum((lead(h) * y[i][j + 2] for j, h in enumerate(c)), lead(0)).v for i in (0, 1)
        ]
    assert marked == {"L": [1, 0], "R": [1, 0]}
    check = test_direction(sides, c, 5)
    m = len(cross) - 5
    assert check == dict(
        dim=15, rank=14, corank=1, slope=8, mD=-m, mU=-2 * (2 - m), mK=-m - 1, tie=True
    )
    return dict(
        cross=cross,
        c=c,
        d={a + b: -h for _, _, g, _ in sides for a, b, h in g},
        endpoint_orders=marked,
        **check,
    )


def lower_orders(directory=RESULTS):
    """Read existing certificates only. No ray enumeration is performed."""
    report = {}
    for n in (4, 5, 6):
        data = read_result(f"fan_{n}.json.gz", directory)
        assert digest(data) == read_result(f"fan_{n}_summary.json", directory)["record_digest"]
        families = rays = 0
        for row in data:
            key = freeze(row["key"])
            e, p, L = key
            if p or L:
                continue
            families += 1
            groups, _ = grp(n, key)
            for ray in row["rays"]:
                c = ray["physical"][: len(groups) - 1] + [0]
                base = min(c)
                for mask, d in zip(e, ray["delta"]):
                    if mask & 3:
                        assert all(
                            d <= value - base for group, value in zip(groups, c) if mask >> group[0] & 1
                        )
                rays += 1
        assert families and rays
        report[str(n)] = dict(families=families, rays=rays, divergent=0)
    return report


def compute(base=RESULTS):
    labels, masks = bridges()
    cuts = {s + "R" + x: assignment(s, x) for s, x in product("LR", repeat=2)}
    assert set(cuts["LRR"]["cross"]) == set(TERMINALS.values())
    return dict(
        legs=LEGS,
        cut_labels=TERMINALS,
        quark_cycles=labels,
        masks=masks,
        order=5,
        particles=7,
        reference="LRR",
        w=1,
        c=SPECTATOR,
        mA=-1,
        mB=0,
        raw_support=original_fan(masks),
        network_prime=prime,
        assignments=cuts,
        lower_order_tree_records=lower_orders(base),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    args = parser.parse_args()
    report = compute(args.out)
    save_result("marked_tree.json", report, args.out)
    print(report["lower_order_tree_records"])
    print(report["raw_support"]["rank"], report["raw_support"]["determinant"], digest(report))
