"""Compare every exceptional virtual cut with the independent recut of the seven-leg trees.

For the two-loop case first undo the union and label quotient of support masks.
Test the fibres of the maps from labelled graphs and from labelled loop edges,
not just equality of the reduced signatures.
"""

import argparse
from functools import lru_cache
from collections import Counter, defaultdict
from itertools import combinations, permutations, product
from pathlib import Path

import graphs as gr
from common import RESULTS, freeze, digest, read_result, save_result
from external import CATALOG, ring_input, theta_input
from target_catalog import subgroup


def mapping(p):
    return tuple(sum(1 << p[i] for i in gr.bits(k)) for k in range(1 << len(p)))


@lru_cache(None)
def decorated(loop, d):
    k, l, trees, terms = loop
    assert len(d) == k and min(d) >= 0 and max(d) < 100
    # Forest complements have length >= 2. A singleton is a distinct colour.
    extra = tuple(((j,), 128 + v) for j, v in enumerate(d))
    return gr.canon_loop((k, l, trees, tuple(sorted(terms + extra))))


@lru_cache(None)
def plain(obj):
    k, l, trees, terms = obj
    return gr.canon_loop((k, l, trees, tuple((a, q) for a, q in terms if len(a) > 1)))


@lru_cache(None)
def rename(obj, mp):
    k, l, trees, terms = obj
    return gr.canon_loop(
        (k, l, trees, tuple(sorted((a, q if len(a) == 1 else mp[q]) for a, q in terms)))
    )


def equivariant(obj):
    """Every edge permutation preserving U,F exactly must preserve d.
    Colours are only used to shorten the list of permutations tested.
    """
    n, l, u, allf = obj
    f = tuple((a, m) for a, m in allf if len(a) != 1)
    d = dict((a[0], m - 128) for a, m in allf if len(a) == 1)
    assert len(d) == n
    tags = defaultdict(list)
    for i in range(n):
        tags[(sum(i in t for t in u), tuple(sorted(m for t, m in f if i in t)))].append(i)
    if all(len(set(d[i] for i in cl)) == 1 for cl in tags.values()):
        return True
    for perm in product(*(permutations(s) for s in tags.values())):
        ip = {i: j for cls, other in zip(tags.values(), perm) for i, j in zip(cls, other)}
        if all(d[i] == d[j] for i, j in ip.items()):
            continue

        def idx(v):
            return tuple(sorted(ip[i] for i in v))

        if tuple(sorted(idx(t) for t in u)) != u:
            continue
        if tuple(sorted((idx(t), q) for t, q in f)) == f:
            return False
    return True


@lru_cache(None)
def decode(side):
    root, vs, edges, at, d = side
    assert len(set(edges)) == len(edges)
    seq = []
    masks, loops = gr.shape(side[:4], record=seq)
    assert len(loops) == len(seq) <= 1
    arms = []
    for i, q in enumerate(d):
        a = gr.sep(side[:4], {i})
        if a:
            assert len(a) == 1 and a[0] in masks
            arms.append((a[0], q))
    assert sorted(m for m, q in arms) == list(masks)
    if loops:
        obj = decorated(loops[0], tuple(d[edges.index(e)] for e in seq[0]))
    else:
        obj = None
    return tuple(sorted(arms)), obj


def put(masks, mp):
    return tuple(sorted((mp[k], v) for k, v in masks))


def predicted(n, ref):
    pool = freeze(ref["side_pool"])
    data = defaultdict(list)
    for pos, row in enumerate(ref["virtual"][str(n)]):
        kind, place, ns, l, r, flag, i, j, raw = row
        left, g = decode(pool[i])
        right, h = decode(pool[j])
        if g is not None:
            left, right, g, h = right, left, h, g
        assert g is None and h[1] == 7 - n and len(left) == n - 2
        for x, y in permutations((0, 1)):
            for p in permutations((2, 3)) if n == 6 else permutations((2, 3, 4)):
                if kind == "W-N" and p[0] > p[1]:
                    continue
                perm = (x, y) + p + ((4, 5) if n == 6 else ())
                mp = mapping(perm)
                c = tuple(int(perm.index(t) >= 4) for t in range(2, n))
                key = (x, c, put(left, mp), put(right, mp), rename(h, mp))
                data[key].append(pos)
    return data


def seen6(base, catalog):
    a = read_result("order5_N6_banks.json.gz", catalog)
    pr = read_result("tree_fibre.json.gz", base)["6"]["profiles"]
    _, levels = ring_input(6, pr, a)
    raw = read_result("ring_fibre.json.gz", base)
    assert not raw["5"]["matches"]
    assert {v[0] for v in raw["6"]["matches"]} == {0, 8}
    records = defaultdict(list)
    for rowid, line in enumerate(raw["6"]["matches"]):
        tag, layer, i, j, *rest = line
        c = tuple(rest[:4])
        assert layer == 0 and c == (0, 0, 1, 1) and rest[4:6] == [0, 1]
        tree, no = levels[0][i]
        arm, ring = levels[1][j]
        assert not no and ring == [rest[6]]
        e, p = pr[tag]
        assert e == [int(tag == 8), int(tag == 0), 0, 0, 1, 0]
        assert p == [[int(i != j and {i, j} <= {0, 1, 5}) for i in range(6)] for j in range(6)]

        def mark(v):
            return tuple(
                (t, min(e[i] + e[j] + p[i][j] for i, j in combinations(gr.bits(t), 2))) for t in v
            )

        obj = decorated(freeze(a["bank"][rest[6]]), tuple(rest[7:]))
        key = (e.index(1), c, mark(tree), mark(arm), obj)
        records[key].append(rowid)
    return records


def seen5(base, catalog):
    sup = read_result("order5_N5_support.json.gz", catalog)
    banks = read_result("order5_N5_banks.json.gz", catalog)
    assert sup["bank"] == banks["bank"]
    _, groups, seq = theta_input(sup)
    ids = {freeze(q): i for i, q in enumerate(sup["bank"])}
    out = defaultdict(set)
    matrix = defaultdict(list)
    for arm, loop in banks["levels"][2]:
        if len(loop) == 1 and sup["bank"][loop[0]][1] == 2:
            matrix[loop[0]].append(arm)
    refs = read_result("theta_fibre.json.gz", base)["matches"]
    for rowid, line in enumerate(refs):
        pos, kind, a, b, w, det, *rest = line
        c = tuple(rest[:3])
        assert sorted((a, b)) == [0, 1] and w == 1 and sorted(c) == [0, 0, 1] and det == 0, line
        uid = seq[pos]
        loop = freeze(sup["bank"][uid])
        obj = decorated(loop, tuple(rest[3 : 3 + loop[0]]))
        masks = groups[uid][kind]
        assert len(masks) == len(rest) - 3 - loop[0]
        lifted = set()
        for mp in subgroup(5):
            active = {mp[t]: v for t, v in zip(masks, rest[3 + loop[0] :])}
            soft = mp[int(1 if a else 2)].bit_length() - 1
            cost = [0] * 3
            for i, v in enumerate(c):
                cost[mp[1 << (i + 2)].bit_length() - 3] = v
            re = rename(obj, mp)
            ring = ids[plain(re)]
            for arm in matrix[ring]:
                if not set(arm) <= active.keys():
                    continue
                for tree, no in banks["levels"][0]:
                    assert not no
                    if set(tree + arm) != active.keys():
                        continue
                    first = tuple((i, active[i]) for i in tree)
                    second = tuple((i, active[i]) for i in arm)
                    lifted.add((soft, tuple(cost), first, second, re))
        assert lifted
        for v in lifted:
            out[v].add(rowid)
    return out


def raw_check(n, records):
    wanted = {(tuple(u for u, v in arm), plain(obj)) for x, c, tree, arm, obj in records}
    raw = gr.treeall(n)
    for l in range(7 - n):
        raw = gr.extend(n - 1 + 2 * l, raw)
    pre = defaultdict(list)
    for graph in sorted(raw):
        z = gr.graphN(graph, n)
        if z is None:
            continue
        masks, p, loops = z
        if len(loops) != 1 or loops[0][1] != 7 - n:
            continue
        assert p == ()
        k = masks, gr.canon_loop(loops[0])
        if k in wanted:
            pre[k].append(graph)
    assert pre.keys() == wanted
    return pre, len(raw)


def check_raw_table(n, pool, keys):
    want = {(tuple(u for u, v in arm), plain(obj)) for x, c, tree, arm, obj in keys}
    data = freeze(pool["unique"])
    assert pool["total"] == {5: 28245, 6: 23040}[n] and len(data) == len(want)
    assert {u for u, g in data} == want and len(want) == {5: 216, 6: 408}[n]
    for key, g in data:
        assert gr.normalize(g) == g
        masks, p, loops = gr.canonicalkey(gr.graphN(g, n))
        assert not p and key == (masks, loops[0]) and len(loops) == 1


def make_table(n, keys):
    pre, total = raw_check(n, keys)
    assert set(map(len, pre.values())) == {1}
    return dict(total=total, unique=[(u, z[0]) for u, z in sorted(pre.items())])


def stage(n, base, catalog, precomputed=None):
    ref = read_result("tree_routes.json", base)
    predicted_records = predicted(n, ref)
    actual = (seen5 if n == 5 else seen6)(base, catalog)
    assert predicted_records.keys() == actual.keys(), (
        n,
        len(predicted_records),
        len(actual),
        next(iter(predicted_records.keys() - actual.keys()), None),
        next(iter(actual.keys() - predicted_records.keys()), None),
    )
    assert set(map(len, predicted_records.values())) == {1}
    # Several decorations of a single representative can be exchanged by
    # its label stabilizer. Keep the full preimage of each labelled key.
    counts = Counter(map(len, actual.values()))
    assert counts == ({1: 5634, 2: 36} if n == 5 else {1: 6210})
    distinct = {q[4] for q in actual}
    assert all(map(equivariant, distinct))
    assert len(distinct) == {5: 306, 6: 392}[n]
    pool = make_table(n, actual) if precomputed is None else precomputed
    check_raw_table(n, pool, actual)
    rows = [[sorted(actual[k]), predicted_records[k][0]] for k in sorted(actual)]
    dim = len(read_result("theta_fibre.json.gz", base)["matches"]) if n == 5 else len(actual)
    fibres = [set() for _ in range(dim)]
    for i, (ids, _) in enumerate(rows):
        for uid in ids:
            fibres[uid].add(i)
    assert all(fibres) and dim == {5: 480, 6: 6210}[n]
    assert Counter(map(len, fibres)) == ({6: 9, 12: 471} if n == 5 else {1: 6210})
    overlaps = sorted({tuple(ids) for ids, _ in rows if len(ids) > 1})
    for i, j in overlaps:
        assert fibres[i] == fibres[j]
    assert len(set(map(frozenset, fibres))) == dim - len(overlaps)
    assert set(v for u, v in rows) == set(range(len(ref["virtual"][str(n)])))
    multiplicities = Counter(v for u, v in rows)
    assert all(
        ref["virtual"][str(n)][v][-1] * (3 if n == 5 else 1) == count
        for v, count in multiplicities.items()
    )
    return dict(
        raw=pool,
        representatives=dim,
        orbits=dim - len(overlaps),
        coincident=overlaps,
        labelled=len(rows),
        routed=len(multiplicities),
        loop_colours=len(distinct),
        signature_digest=digest(sorted(actual)),
        pairs=rows,
    )


def compute(base=RESULTS, catalog=CATALOG, reference=None):
    return {
        str(n): stage(n, base, catalog, reference[str(n)]["raw"] if reference else None) for n in (5, 6)
    }


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, default=RESULTS)
    ap.add_argument("--catalog", type=Path, default=CATALOG)
    cfg = ap.parse_args()
    result = compute(cfg.out, cfg.catalog)
    save_result("moving_join.json.gz", result, cfg.out)
    print({n: (z["orbits"], z["labelled"], z["routed"]) for n, z in result.items()})
