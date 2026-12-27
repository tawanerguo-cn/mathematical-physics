"""Exact reconstruction of five-leg graph pairs from three-loop cone certificates.

Bits 0,1 are the soft and hard marks p,c. Bit 2 is the spectator j of positive
share order. Bits 3,4 are the two other spectators a,b. No ray is accepted by
an inequality cut alone: every candidate is checked on the original f fan.
"""

from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, product
from math import gcd
import argparse
import json
from pathlib import Path

from common import RESULTS, read_result, save_result
import loops3 as gen

ALL = gen.ALL
CAP = {3: 2, 5: 2, 6: 1, 9: 1, 17: 1}
RATE = {3: (1, 0, 1), 5: (1, 1, 0), 6: (0, 1, 0), 9: (1, 0, 0), 17: (1, 0, 0)}
FLAG = {3: 1, 5: 2, 6: 4, 9: 8, 17: 8}


def bits(mask):
    while mask:
        v = mask & -mask
        yield v.bit_length() - 1
        mask -= v


def caps():
    for mask in range(32):
        keys = [1 << i | 1 << j for i, j in combinations(bits(mask), 2)]
        if not keys:
            yield 99, 0, (0, 0, 0)
            continue
        minimum = min(CAP.get(q, 0) for q in keys)
        use = [q for q in keys if CAP.get(q, 0) == minimum]
        (rate,) = {RATE.get(q, (0, 0, 0)) for q in use}
        fl = 0
        for q in use:
            fl |= FLAG.get(q, 0)
        yield minimum, fl, rate


LIMIT, ACTIVE, COEF = zip(*caps())


def physical_action(kind, ns, root):
    """Full action on original edge indices, including parallel bare edges."""
    start = [sum(ns[:i]) for i in range(len(ns))]
    index = lambda j: 0 if j == root else j + int(j < root)
    for act in gen.actions(kind):
        if any(ns[i] != ns[j] for i, (j, flip) in enumerate(act)):
            continue
        marks, edges = [], []
        for i, (j, flip) in enumerate(act):
            m = list(range(start[j], start[j] + ns[j]))
            f = list(range(start[j] + j, start[j] + j + ns[j] + 1))
            marks.extend(m[::-1] if flip else m)
            edges.extend(f[::-1] if flip else f)
        if marks[root] != root:
            continue
        up = [0] + [index(t) for j, t in enumerate(marks) if j != root]
        yield tuple(up), tuple(edges.index(i) for i in range(len(edges)))


def group_data(base=RESULTS):
    cone = read_result("loops3_cones.json.gz", base)
    refined = read_result("loops3_combined.json.gz", base)
    assert cone["kinds"] == "KPT" and refined["kinds"] == "T"
    ix = iter(refined["pieces"])
    tally = defaultdict(Counter)
    full = set()
    for ((kind, ns, root, sym), configs), (stats, entries) in zip(
        gen.bank("KPT"), cone["pieces"], strict=True
    ):
        if kind == "T":
            ring_stats, extra = next(ix)
            assert sorted(row for row in entries if row[1] == 4) == sorted(extra)
            assert ring_stats[0] == 60 * len(configs)
            tally[kind]["refined_cases"] += ring_stats[0]
            tally[kind]["refined_hits"] += len(extra)
        assert len(entries) == stats[-1] and stats[0] == 5 * len(configs)
        here = tally[kind]
        here["root_shapes"] += 1
        here["configs"] += len(configs)
        here["cases"] += stats[0]
        here["rays"] += stats[1]
        here["peak"] = max(here["peak"], stats[2])
        here["both_coefficients"] += stats[5]
        here["nonnegative_and_global_zero"] += stats[6]
        here["internally_fixed"] += stats[7]
        transforms = tuple(physical_action(kind, ns, root))
        assert set(t for t, p in transforms) == set(sym)
        hits = {3: set(), 4: set()}
        for idx, k, *row in entries:
            assert k in hits
            n, _, _, _ = gen.chart(k)
            a, b = row[:2]
            assert a + b == 1
            assert row[2:n] == ([0, 0, 0, 1] if k == 3 else [1, 0, 0, 0, 0])
            d = tuple(row[n:-1])
            assert row[-1] in ({4} if kind == "T" else {4, 5, 6, 7})
            hits[k].add((idx, a, b, d, row[-1]))
            loc = configs[idx]
            assert 0 not in loc
            for l, r in ((3, 4), (4, 3)):
                seq = [loc[i] for i in (b, a, 2, l, r)]
                # Soft leg is at index 0 if a=1 and at index 1 if b=1.
                rr = min(
                    (tuple(q[x] for x in seq), tuple(d[j] for j in perm))
                    for q, perm in transforms
                )
                full.add((kind, ns, root, *rr, row[-1]))
        assert hits[3] == hits[4] and len(hits[3]) * 2 == len(entries)
    assert next(ix, None) is None
    for k, *_ in full:
        tally[k]["fixed_labels"] += 1
    return sorted(full), {k: dict(v) for k, v in sorted(tally.items())}


@lru_cache(None)
def trees(mask, ring):
    """Return (bridges, single multiscale cycle) for a branch with given leaf mask."""
    if mask.bit_count() == 1:
        return () if ring else (((), ()),)
    incoming = (mask,) if mask != ALL else ()
    out = []
    first = mask & -mask
    m = (mask - 1) & mask
    while m:
        if m & first:
            for r in range(int(ring) + 1):
                for (x, q), (y, z) in product(trees(m, r), trees(m ^ mask, ring - r)):
                    out.append((tuple(sorted(incoming + x + y)), q + z))
        m = (m - 1) & mask
    if ring and mask.bit_count() >= 3:

        def cycle(rest, parts):
            if not rest:
                if len(parts) < 2 or parts[0] > parts[-1]:
                    return
                for sub in product(*(trees(t, 0) for t in parts)):
                    out.append(
                        (
                            tuple(sorted(incoming + sum((row for row, _ in sub), ()))),
                            parts,
                        )
                    )
                return
            a = rest
            while a:
                cycle(rest ^ a, parts + (a,))
                a = (a - 1) & rest

        cycle(mask, ())
    assert len(out) == len(set(out))
    return tuple(sorted(out))


def groups(loc):
    return tuple(
        sum(1 << j for j, x in enumerate(loc) if x == i) for i in range(1, max(loc) + 1)
    )


@lru_cache(None)
def below(parts, use):
    out = []
    for j in range(len(parts)) if use else (-1,):
        for choices in product(
            *(trees(mask, int(i == j)) for i, mask in enumerate(parts))
        ):
            out.append(
                (
                    tuple(sorted(sum((b for b, r in choices), ()))),
                    sum((r for b, r in choices), ()),
                )
            )
    assert len(out) == len(set(out))
    return tuple(sorted(out))


def projected(n, trees, forests, d, top):
    """Eliminate internal columns without imposing any artificial d>=0 rows."""
    basis = {}
    conditions = set()

    def hold(r):
        for p, v in basis.items():
            if r[p]:
                r = tuple(v[p] * x - r[p] * y for x, y in zip(r, v))
                h = gcd(*r)
                if not h:
                    return
                r = tuple(x // h for x in r)
        if not any(r):
            return
        i = next(k for k, x in enumerate(r) if x)
        if i <= n:
            basis[i] = r
        else:
            s = r[n + 1 :]
            assert sum(s) == 0
            h = gcd(*s) * (1 if r[i] > 0 else -1)
            conditions.add((s[0] // h, s[1] // h))

    def add(mask, vec):
        hold(tuple((mask >> i) & 1 for i in range(n)) + (-1,) + tuple(-x for x in vec))

    def value(mask):
        return sum(d[j] for j in bits(mask)) - top

    assert max(map(value, trees)) == 0
    for tree in trees:
        if value(tree) == 0:
            add(tree, (0, 0, 0))
    flags = 0
    for F, mask in forests:
        v = value(F)
        assert v <= LIMIT[mask]
        if v == LIMIT[mask]:
            flags |= ACTIVE[mask]
            add(F, COEF[mask])
    if len(basis) != n + 1:
        return None
    return flags, tuple(sorted(conditions))


@lru_cache(None)
def polynomials(kind, ns, root):
    return gen.template(kind, ns, root)


def block_profile(block):
    kind, ns, root, loc, d, top = block
    n, loop, tt, ff = polynomials(kind, ns, root)
    assert len(d) == n
    parts = groups(loc)
    forest = [(F, sum(parts[i] for i in bits(mask))) for F, mask in ff]
    check = projected(n, tt, forest, d, top)
    assert check is not None
    return check


@lru_cache(None)
def assignments(n, bounds):
    pairs = list(combinations(range(n), 2))
    rows = []
    for top in range(4):
        for d in product(range(top + 1), repeat=n):
            if max(d) != top:
                continue
            if any(d[i] + d[j] - top > h for (i, j), h in zip(pairs, bounds)):
                continue
            rows.append((d, top))
    return rows


@lru_cache(None)
def ring_options(parts):
    if not parts:
        return (((), 0, 0, ()),)
    n = len(parts) + 1
    tt = [1 << i for i in range(n)]
    ff = [(1 << i | 1 << j, sum(parts[i:j])) for i, j in combinations(range(n), 2)]
    out = []
    for d, M in assignments(n, tuple(LIMIT[s] for F, s in ff)):
        view = projected(n, tt, ff, d, M)
        if view is not None:
            out.append((d, M, *view))
    return tuple(out)


def flag(bridges):
    f = 0
    for b in bridges:
        f |= ACTIVE[b]
    return f


@lru_cache(None)
def branch_options(parts, ring):
    opts = below(parts, ring) if parts else trees(ALL, ring)
    out = []
    for idx, (masks, cycle) in enumerate(opts):
        f = flag(masks)
        for d, M, add, cond in ring_options(cycle):
            out.append((idx, d, M, f | add, cond))
    return tuple(out)


@lru_cache(None)
def valid(fl, left, right):
    if not fl & 10:
        return False
    mix = (fl & 6) == 6
    if not (fl & 1 or mix):
        return False
    rows = set(left + right)
    if mix:
        rows.add((0, 1))
    return len(rows) >= 2


def match(base=RESULTS):
    blocks, stats = group_data(base)
    ordinary = branch_options((), False)
    other = branch_options((), True)
    assert len(ordinary) == 105 and len(trees(ALL, 1)) == 825
    bykind = defaultdict(Counter)
    trials = Counter()
    table = []
    for index, block in enumerate(blocks):
        kind, ns, root, loc, d, top = block
        f, eq = block_profile(block)
        parts = groups(loc)
        for label, l, r in (
            (("theta", False, False), ("same", True, False), ("opposite", False, True))
            if kind == "T"
            else ((kind, False, False),)
        ):
            ll = branch_options(parts, l)
            rr = other if r else ordinary
            trials[label] += len(ll) * len(rr)
            for i, u, mu, x, xx in ll:
                for j, v, mv, y, yy in rr:
                    if valid(f | x | y, eq, xx + yy):
                        slope = 4 + top + mu + mv
                        bykind[label][slope] += 1
                        table.append((index, label, i, j, u + v, slope))
                        if label == "theta":
                            # Each original bridge can receive a bubble.
                            # A two-leaf binary subtree can also receive a triangle.
                            lm = below(parts, False)[i][0]
                            rm = trees(ALL, False)[j][0]
                            for side, masks in enumerate((lm, rm)):
                                for mask in masks:
                                    bykind["bubble" + str(side)][8 + LIMIT[mask]] += 1
                                    if mask.bit_count() == 2:
                                        bykind["triangle" + str(side)][
                                            8 + LIMIT[mask]
                                        ] += 1
                                bykind["root_bubble" + str(side)][8] += 1
    return dict(
        blocks=blocks,
        stats=stats,
        trials=dict(trials),
        bridge_trees=len(ordinary),
        cycle_trees=len(trees(ALL, 1)),
        cycle_options=len(other),
        positions={k: dict(v) for k, v in sorted(bykind.items())},
        matches=table,
    )


def raw_sides(data, row, extra=None):
    """Reconstruct a pair as (root, vertices, signed edge orders, ports).

    The port order here is p,c,a,b,j to put a zero share first. Entry extra,
    if present, is (side, 'bubble'/'triangle'/'root', mask) on a theta row.
    """
    idx, label, i, j, ring_d, slope = row
    kind, ns, root, loc, bd, top = data["blocks"][idx]
    parts = groups(loc)
    sig = [below(parts, label == "same")[i], trees(ALL, label == "opposite")[j]]
    ans = []
    for side, (bridges, cycle) in enumerate(sig):
        if side:
            r = 0
            edges = []
            starts = [(ALL, None)]
            count = 1
        else:
            r, wires, ports = gen.wires(kind, ns, root)
            edges = [(u, v, -d) for (u, v), d in zip(wires, bd, strict=True)]
            starts = list(zip(parts, ports, strict=True))
            count = 1 + max(max(a, b) for a, b in wires)
        hit = extra if extra is not None and extra[0] == side else None
        at = [None] * 5

        def add_node():
            nonlocal count
            t = count
            count += 1
            return t

        def make(mask, parent):
            if mask.bit_count() == 1:
                assert parent is not None
                at[mask.bit_length() - 1] = parent
                return
            if parent is None:
                v = r
            else:
                assert mask in bridges
                v = add_node()
                d = -LIMIT[mask]
                if hit == (side, "bubble", mask):
                    x, y = add_node(), add_node()
                    edges.extend([(parent, x, d), (x, y, d), (x, y, d), (y, v, d)])
                else:
                    edges.append((parent, v, d))
            if cycle and mask == sum(cycle):
                group = cycle
                lengths = ring_d
            elif hit == (side, "triangle", mask):
                assert mask.bit_count() == 2
                group = tuple(1 << b for b in bits(mask))
                lengths = [LIMIT[mask]] * 3
            else:
                group = None
            if group:
                points = [v] + [add_node() for _ in group] + [v]
                edges.extend(
                    (points[t], points[t + 1], -d) for t, d in enumerate(lengths)
                )
                for t, q in enumerate(group):
                    make(q, points[t + 1])
                return
            children = [b for b in bridges if b != mask and b & mask == b]
            children = [
                b for b in children if not any(b != c and b & c == b for c in children)
            ]
            left = mask ^ sum(children)
            children.extend(1 << b for b in bits(left))
            assert len(children) == 2 and (children[0] | children[1]) == mask
            for q in children:
                make(q, v)

        for mask, parent in starts:
            make(mask, parent)
        if hit == (side, "root", ALL):
            x, y = add_node(), add_node()
            edges.extend([(x, y, 0), (x, y, 0), (y, r, 0)])
            r = x
        assert all(v is not None for v in at)
        deg = Counter(at)
        for u, v, d in edges:
            deg[u] += 1
            deg[v] += 1
        assert len(deg) == count and all(deg[t] == 3 - (t == r) for t in range(count))
        ans.append((r, set(range(count)), edges, [at[k] for k in (0, 1, 3, 4, 2)]))
    return ans


def insertions(data, row):
    idx, label, i, j, ring_d, slope = row
    assert label == "theta" and slope == 8
    parts = groups(data["blocks"][idx][3])
    lm = below(parts, False)[i][0]
    rm = trees(ALL, False)[j][0]
    for side, masks in enumerate((lm, rm)):
        for mask in masks:
            yield (side, "bubble", mask), 8 + LIMIT[mask]
            if mask.bit_count() == 2:
                yield (side, "triangle", mask), 8 + LIMIT[mask]
        yield (side, "root", ALL), 8


def verify_drawings(data):
    from local_rank import test_direction

    used = set()
    tests = []
    count = defaultdict(Counter)
    for i, row in enumerate(data["matches"]):
        key = (row[1], row[-1])
        cases = [(key, None, row[-1])]
        if row[1] == "theta":
            for e, s in insertions(data, row):
                name = e[1] + ("_bubble" if e[1] == "root" else "") + str(e[0])
                count[name][s] += 1
                cases.append(((name, s), e, s))
        for k, e, s in cases:
            if k in used:
                continue
            used.add(k)
            order = 5 if k[0] == "theta" else 6
            sides = raw_sides(data, row, e)
            vals = test_direction(sides, [0, 0, 1], order)
            assert vals["corank"] == 1 and vals["slope"] == s and vals["tie"]
            assert vals["dim"] == (15 if order == 5 else 18)
            tests.append((k, i, e, vals))
    for k, m in count.items():
        want = {int(i): v for i, v in data["positions"][k].items()}
        assert want == dict(m)
    return tests


def lower_check(data,base=RESULTS):
    """Full key comparison with the independent order-five seven-leg recut."""
    import moving_join as mj

    ref = mj.predicted(5, read_result("tree_routes.json",base))
    want = {k for k in ref if k[:2] == (0, (0, 0, 1))}

    def decode(side):
        root, vertices, edges, at = side
        return mj.decode(
            (
                root,
                sum(1 << i for i in vertices),
                tuple((i, j) for i, j, v in edges),
                tuple(at),
                tuple(-v for i, j, v in edges),
            )
        )

    out = {}
    for seq, row in enumerate(data["matches"]):
        if row[1] != "theta":
            continue
        left, right = raw_sides(data, row)
        lo, loop = decode(left)
        ro, plain = decode(right)
        assert plain is None
        key = (0, (0, 0, 1), ro, lo, loop)
        assert key not in out and key in want
        out[key] = seq
    assert set(out) == want and len(out) == 945
    return [[out[key], ref[key]] for key in sorted(out)]


def compute(base=RESULTS):
    q = match(base)
    assert q["positions"]["theta"] == {8: 945}
    assert q["trials"]["same"] == 0
    q["drawing_checks"] = verify_drawings(q)
    allpos = Counter()
    for name, positions in q["positions"].items():
        if name != "theta":
            allpos.update(positions)
    q["fixed_label_total"] = dict(allpos)
    q["labelled_total"] = {s: 6 * n for s, n in allpos.items()}
    # Normalize integer dictionary keys before the canonical byte comparison.
    return json.loads(json.dumps(q))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    parser.add_argument("--drawings-only", action="store_true")
    cfg = parser.parse_args()
    if cfg.drawings_only:
        obj = read_result("loops3_matches.json.gz", cfg.out)
        print(len(verify_drawings(obj)), "independent checks")
    else:
        result = compute(cfg.out)
        save_result("loops3_matches.json.gz", result, cfg.out)
        print(result["positions"])
        print(result["fixed_label_total"], result["labelled_total"])
    records = lower_check(read_result("loops3_matches.json.gz", cfg.out),cfg.out)
    save_result("loops3_lower.json.gz", records, cfg.out)
    print(len(records), "exact lower-order keys")
