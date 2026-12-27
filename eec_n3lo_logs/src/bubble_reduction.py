"""Read-only reductions of the seven- and eight-particle double-tree catalogues.

Indices in trees8 matches are zero-based.  Only pairs of leaves with a common
binary parent on each side are tested. No external programs are needed.
"""
import argparse
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import permutations, product
from pathlib import Path

from common import RESULTS, digest, read_result, save_result


PAIRS = tuple((i, j, (1 << i) | (1 << j)) for j in range(8) for i in range(j))
ALL = 255


def height_table(profile, n=8):
    e, levels = profile
    return [min((e[i]+e[j]+levels[i][j] for i, j, pair in PAIRS
                 if pair & mask == pair), default=-1) for mask in range(1 << n)]


def prefilt(row, height):
    """Necessary conditions if a common pair of sibling leaves occurs."""
    used, masks = row[3], row[11:]
    for bit, (i, j, pair) in enumerate(PAIRS):
        if not (used >> bit) & 1:
            continue
        if any(mask & pair not in (0, pair) for mask in masks):
            continue
        if any(mask & pair and height[mask] == height[pair] for mask in masks):
            yield i, j, pair


def refine(row, height, pair):
    """Strict condition (51.6), with the specified pair imposed on BOTH trees."""
    used, masks = row[3], row[11:]
    assert masks[-1] == ALL
    required = {mask: 1 << j for j, mask in enumerate(masks[:-1])}
    target = (1 << len(required)) - 1
    active = defaultdict(list)
    for bit, (_, _, dimer) in enumerate(PAIRS):
        if (used >> bit) & 1:
            h = max(height[m] for m in masks if m & dimer == dimer)
            active[h].append(dimer)

    @lru_cache(None)
    def nodes(x):
        if x.bit_count() == 1:
            return {0: [()]}
        if x & pair not in (0, pair):
            return {}
        if not any(height[x] == height[m] and x & m == x for m in masks):
            return {}
        if not any(x & dimer == dimer for dimer in active[height[x]]):
            return {}
        out = defaultdict(list)
        a = (x - 1) & x
        while a:
            if a & (x & -x):
                for left, t1 in nodes(a).items():
                    for right, t2 in nodes(x ^ a).items():
                        label = left | right | required.get(x, 0)
                        out[label].extend(t + u + (x,) for t in t1 for u in t2)
            a = (a - 1) & x
        return out

    trees = nodes(ALL)
    for i, ll in trees.items():
        for j, rr in trees.items():
            if i > j or i | j != target:
                continue
            for a in ll:
                for b in rr:
                    if i == j and a > b:
                        continue
                    assert pair in a and pair in b
                    yield tuple(sorted((tuple(sorted(a[:-1])), tuple(sorted(b[:-1])))))
    nodes.cache_clear()


@lru_cache(None)
def fermions(tree):
    """With all leaves fermionic, pair paths and identify the path at the current."""
    active = {1 << i: i for i in range(8)}
    paths = []
    for x in tree + (ALL,):
        a, b = (v for v in active if v & x == v)
        i, j = active.pop(a), active.pop(b)
        if i is not None and j is not None:
            paths.append(tuple(sorted((i, j))))
            active[x] = None
            if x == ALL:
                assert len(paths) == 4
                return tuple(sorted(paths)), paths[-1]
        else:
            active[x] = i if i is not None else j
    return None


def key(trees, h, remap):
    return tuple(sorted(tuple(sorted((remap[m], h[m]) for m in t)) for t in trees))


@lru_cache(None)
def relabelings(c, omit=-1, swap=False):
    """Map two hard-share and three soft-share labels to the seven-body ordering."""
    groups = [[i+2 for i, v in enumerate(c) if i+2 != omit and v == x]
              for x in (0, 1)]
    assert tuple(map(len, groups)) == (2, 3)
    for_bit = ((2, 1) if swap else (1, 2)) + (0,) * len(c)
    maps = []
    for p in permutations(groups[0]):
        for q in permutations(groups[1]):
            table = list(for_bit)
            for j, i in enumerate(p + q, 2):
                table[i] = 1 << j
            maps.append(tuple(sum(t for j, t in enumerate(table) if mask >> j & 1)
                              for mask in range(1 << len(table))))
    return maps


def seven_data(base):
    data = read_result("tree_fibre.json.gz", base)["7"]
    assert len(data["matches"]) == 13500
    counts = Counter()
    old = {False: set(), True: set()}
    heights = {}
    for row in data["matches"]:
        idx = row[0]
        first = data["profiles"][idx][0][:2]
        assert first in ([0, 1], [1, 0])
        swap = first == [1, 0]
        if idx not in heights:
            heights[idx] = height_table(data["profiles"][idx], 7)
        trees = row[1:6], row[6:11]
        assert not any(x.bit_count() == 2 for x in set(trees[0]) & set(trees[1]))
        assert row[-1] == 1
        for mapping in relabelings(tuple(row[11:16]), swap=swap):
            old[swap].add(key(trees, heights[idx], mapping))
        counts[str(swap)] += 1
    assert old[True] == old[False]
    return old[False], dict(counts)


def exceptional_seven():
    """Section 33.6. Keep both the tree masks/heights and the distinguished port."""
    from tree_routes import templates, cut, graph, tree_masks, mass_order

    allowed = {"D-": set(), "W-N": set()}
    height = [0 if m.bit_count() < 2 else mass_order(m) for m in range(128)]
    for spec in templates():
        kind, _, ns, *_ = spec
        if kind not in allowed:
            continue
        g = graph(spec)
        for z, a, b in product("LR", repeat=3):
            if (a if kind == "D-" else z) != "L":
                continue
            c = cut(g, (z, ns, a, b))
            if not c or len(c[-1]) != 7:
                continue
            side, _, cross = c
            tree = tree_masks(side)
            slot, = [k for k, e in enumerate(cross) if k and "W" in e]
            # Cross is ordered S,H,A,B,J,X,Y, tree masks S,H,A,B,X,Y,J.
            port = (1, 2, 4, 8, 64, 16, 32)[slot]
            for perm in relabelings((0, 0, 1, 1, 1), swap=True):
                allowed[kind].add((key(tree, height, perm), perm[port]))
    return allowed


def check_parent(trees, h, row, i, j, pair, old, swap, extras):
    c = tuple(row[4:10])
    assert row[10] == 1 and c[i-2] == c[j-2]
    shortened = tuple(tuple(m for m in t if m != pair) for t in trees)
    # Omit j.  All nontrivial masks still present contain i and j together or neither.
    # The target set is already closed under permutations within either share class.
    perm = relabelings(c, j, swap)[0]
    result = key(shortened, h, perm)
    if result in old:
        return "parent_in_33"
    target = result, perm[1 << i]
    kind, = [name for name, cases in extras.items() if target in cases]
    return "extra_33.6_" + kind


def compute(base=RESULTS):
    base = Path(base)
    old, counts7 = seven_data(base)
    extras = exceptional_seven()
    data = read_result("trees8.json.gz", base)["8"]
    profiles = read_result("profiles8.json.gz", base)["8"]["profiles"]
    assert data["profiles_digest"] == digest(profiles)
    matches = data["matches"]
    assert len(matches) == 7416 and data["match_digest"] == digest(matches)
    counts = {False: defaultdict(Counter), True: defaultdict(Counter)}
    examples = {}
    pre = Counter()
    height = {}
    total_siblings = Counter()
    for index, row in enumerate(matches):
        e, z = profiles[row[0]]
        assert row[10] == z[0][1] == 1
        if row[0] not in height:
            height[row[0]] = height_table(profiles[row[0]])
        h = height[row[0]]
        m = 2 * sum(e) + sum(max(r[:k]) for k, r in enumerate(z) if k)
        for i, j, mask in prefilt(row, h):
            assert mask != 3
            assert e[i] == e[j] and e[0] + e[1] == 1
            swap = bool(e[0])
            role = ("marked" if i < 2 else "unmeasured") + ("_soft" if e[i] else "_hard")
            label = f"{role}_m{m}_d{h[mask]}"
            pre[label] += 1
            record = counts[swap][label]
            record["rows"] += 1
            count = 0
            for trees in refine(row, h, mask):
                count += 1
                common = [x for x in set(trees[0]) & set(trees[1]) if x.bit_count() == 2]
                total_siblings[len(common)] += 1
                record["pairs"] += 1
                record["ns_f3"] += int(fermions(trees[0]) is not None and
                                        fermions(trees[0]) == fermions(trees[1]))
                item = dict(row=index, profile=row[0], pair=mask, trees=trees)
                if not swap:
                    examples.setdefault(label, item)
                if i >= 2:
                    assert m - h[mask] == 8
                    status = check_parent(trees, h, row, i, j, mask, old, swap, extras)
                    record[status] += 1
                    if not swap and status != "parent_in_33":
                        examples.setdefault(label + "_new", item)
            assert count <= row[2]
    assert counts[False] == counts[True]
    assert all(v["ns_f3"] == 0 for v in counts[False].values())
    out = {k: dict(v) for k, v in counts[False].items()}
    return dict(seven_by_mark_order=counts7, seven_common_pairs=0,
                eight_rows=len(matches), eight_by_either_order=out,
                prefilter_both_orders=dict(pre),
                common_pair_multiplicity={str(n): v for n, v in total_siblings.items()},
                examples_hard_first=examples)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    args = parser.parse_args()
    result = compute(args.out)
    save_result("bubble_reduction.json", result, args.out)
    print(result["eight_by_either_order"])
