"""Certify the fixed 8 / moving 10 single-cut example of §129."""

import argparse
from itertools import combinations
from pathlib import Path

import numpy as np

from common import RESULTS, digest, read_result, save_result
from core_multi8_verify import INSIDE, PAIRS, PERMS, lab_rank
from tree_fixed import binary, lab, network, shape
from trees8 import read_profiles, slope


LEFT = [18, 40, 68, 86, 126, 129]
RIGHT = [12, 80, 112, 130, 131, 243]
MASKS = LEFT + RIGHT
SHARE = [0, 0, 1, 1, 1, 1]


def bridge_orders(masks, e, lam):
    theta = [e[i] + e[j] + lam[i][j] for i, j in PAIRS]
    return [min(theta[t] for t in INSIDE[mask]) for mask in masks]


def raw_network(d):
    # Absent pairs have no source. The sentinel is below every thermal path.
    heights = [-100] * len(PAIRS)
    sources = [[] for _ in PAIRS]
    for i, mask in enumerate(MASKS):
        for k in INSIDE[mask]:
            if heights[k] < d[i]:
                heights[k], sources[k] = d[i], []
            if heights[k] == d[i]:
                sources[k].append(i)
    return heights, sources


def verify(energy, c, d, target, dim):
    assert len(d) == 12
    results = []
    for augmented in (False, True):
        orders = d + [0]
        if augmented:
            h, src = network(MASKS + [255], orders)
        else:
            h, src = raw_network(d)
        lab_data, lam, lab_dim = lab(energy, orders, h, src)
        f_data, f_dim = shape(c, orders, h, src)
        # The shared rank routines use a thirteenth length column.  In the
        # raw graph no source uses it, so it adds exactly one null direction.
        extra = int(not augmented)
        assert lab_data == f_data == target
        assert lab_dim == f_dim == dim + extra
        if not augmented:
            unit = np.eye(12, dtype=np.int64)
            rows = [[unit[i] for i in a] for a in src]
            assert lab_rank(energy, lam, d, h, rows, []) == dim
        results.append(dict(augmented=augmented, lab_rank=21 + int(augmented) - dim,
                            f_rank=19 + int(augmented) - dim))
    w, a, b, total = target
    return dict(energy=energy, share=c, d=d, label=target, dimension=dim, ranks=results,
                integer=total + 3*(a + b) - sum(d), slope=w + total + 2*(a + b))


def isolate(base, profiles):
    source = read_result("trees8.json.gz", base)["8"]["matches"]
    ids = sorted((m, i) for i in {v[0] for v in source}
                 for m, a, b in [slope(profiles[i])] if (a, b) == (0, 1))
    assert [i for m, i in ids if m == 10] == [36, 41, 114, 461]
    assert {m for m, _ in ids} == {8, 9, 10, 11, 14}
    stats, hits = [], []
    for value, pid in ids:
        m = int(value)
        e0, l0 = profiles[pid]
        seen = set()
        hit = 0
        for perm in PERMS:
            e = [e0[i] for i in perm]
            lam = [[l0[i][j] for j in perm] for i in perm]
            key = tuple(e) + tuple(lam[i][j] for i, j in PAIRS)
            if key in seen:
                continue
            seen.add(key)
            d = bridge_orders(MASKS + [255], e, lam)
            h, src = network(MASKS + [255], d)
            values, realized, dim = lab(e, d, h, src)
            if realized == lam and values == [1, 0, 1, m-3] and dim == 1:
                hit += 1
                hits.append(dict(profile=pid, slope=m, energy=e, d=d[:-1],
                                 d80=d[MASKS.index(80)]))
        stats.append(dict(slope=m, profile=pid, distinct=len(seen), hits=hit))
    return stats, hits


def degree_witness(e, d):
    # The core R=(h,s,j) has the two height-one edges hj and sj.
    # Outside R keep just the following labelled height-zero edges.  The
    # thermal edges attach to h, and Rx uses the bridge with mask 243.
    names = ["R", "a", "b", "x", "y", "t"]
    slot = [0, 2, 3, 4, 5, 6]
    edges = [(0, 1), (0, 2), (0, 3), (0, 4), (0, 5), (1, 2),
             (1, 3), (1, 5), (2, 4), (3, 4), (3, 5), (4, 5)]
    heights, _ = raw_network(d)
    net = {(i, j): t - e[i] - e[j] for (i, j), t in zip(PAIRS, heights)}
    assert {(i, j) for (i, j), t in net.items() if t > 0} == {(0, 7), (1, 7)}
    for i, j in edges:
        u, v = slot[i], slot[j]
        assert net[u, v] == 0 or u == 0 and e[v] == 0
    wanted = {tuple(2 + (j == k)*sgn for j in range(3))
              for k in range(3) for sgn in (-1, 1)}
    result = {}
    for tree in combinations(edges, 5):
        component = {0}
        for _ in range(5):
            for i, j in tree:
                if i in component or j in component:
                    component.update((i, j))
        if len(component) != 6:
            continue
        deg = [sum(i in a for a in tree) for i in range(6)]
        if deg[1:3] == [1, 1] and tuple(deg[3:]) in wanted:
            key = "".join(map(str, deg[3:]))
            result.setdefault(key, [names[i] + names[j] for i, j in tree])
    assert len(result) == len(wanted)
    return result


def compute(base=RESULTS):
    binary(LEFT)
    binary(RIGHT)
    profiles = read_profiles(8, base)
    e, lam = profiles[41]
    ef = e.copy()
    ef[1] = 0
    dm, df = (bridge_orders(MASKS, v, lam) for v in (e, ef))
    plus = lambda u, v: [a+b for a, b in zip(u, v, strict=True)]
    moving = verify(e, SHARE, dm, [1, 0, 1, 7], 1)
    fixed = verify(ef, SHARE, df, [1, 0, 0, 7], 1)
    common = verify(plus(e, ef), plus(SHARE, SHARE), plus(dm, df), [2, 0, 1, 14], 2)
    assert moving["integer"] == fixed["integer"] == -4
    assert [moving["slope"], fixed["slope"]] == [10, 8]
    assert [m for m, a, b in zip(MASKS, dm, df) if a != b] == [18, 86, 130]
    stats, hits = isolate(base, profiles)
    assert [(a["slope"], a["profile"], a["d80"]) for a in hits] == [(9, 35, 2), (10, 41, 2)]
    assert hits[1]["energy"] == e and hits[1]["d"] == dm
    return dict(left=LEFT, right=RIGHT, moving=moving, fixed=fixed, common=common,
                isolation=stats, surviving_labels=hits, low_trees=degree_witness(e, dm))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", type=Path, default=RESULTS)
    parser.add_argument("--out", type=Path, default=RESULTS)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    obj = compute(args.base)
    if args.check:
        assert read_result("fixed_soft.json", args.out) == obj
    else:
        save_result("fixed_soft.json", obj, args.out)
    print(obj["isolation"])
    print("digest", digest(obj))
