"""Section 83. Moving f-axis multiplicities in the two-ring six-real class."""
import argparse
from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations
from pathlib import Path

from common import RESULTS, digest, read_result, save_result
from planar6r import EXPECTED, SOURCE


# Relabel only spectators. The two measured labels already occur in both orders.
PERMS = [(0, 1, *p) for p in permutations(range(2, 6))]
RENAME = [tuple(sum((1 << p[i]) for i in range(6) if m >> i & 1) for m in range(64)) for p in PERMS]
SHARES = [bytes(int(p.index(i) >= 4) for i in range(2, 6)) for p in PERMS]


def collect(data):
    levels, cycles = data["levels"], data["cycles"]

    @lru_cache(None)
    def relabel(layer, idx, kind, attached):
        """For each permutation return the side topology and edge transport."""
        masks, tags = levels[layer][idx]
        result = []
        for ren in RENAME:
            bridges = sorted((ren[m], t) for t, m in enumerate(masks))
            order = [e for _, e in bridges]
            parts = []
            start = len(masks)
            for tag in tags:
                gs = tuple(ren[m] for m in cycles[tag])
                end = start + len(gs) + 1
                path = tuple(range(start, end))
                if gs[0] > gs[-1]:
                    gs, path = gs[::-1], path[::-1]
                parts.append((gs, path))
                start = end
            parts.sort()
            for _, path in parts:
                order.extend(path)
            if kind:
                order.extend(range(start, start + 3))
            shape = (kind, ren[attached], tuple(x for x, _ in bridges), tuple(g for g, _ in parts))
            result.append((shape, tuple(order)))
        return result

    @lru_cache(None)
    def canonical(a, b):
        best, keep = None, []
        for t, ((x, u), (y, v)) in enumerate(zip(relabel(*a), relabel(*b))):
            assert x != y
            reverse = x > y
            key = (y, x) if reverse else (x, y)
            if best is None or key < best:
                best, keep = key, []
            if best == key:
                keep.append((SHARES[t], u, v, reverse))
        assert 24 % len(keep) == 0
        return best, keep

    @lru_cache(None)
    def skeleton(profile, side):
        layer, idx, kind, attached = side
        bridges, rings = levels[layer][idx]
        theta = data["bridge_orders"][profile]
        base = bytes(theta[m] for m in bridges)
        n = sum(len(cycles[t]) + 1 for t in rings)
        append = bytes([theta[attached]]) * 3 if kind else b""
        return base, n, append

    groups, sizes = {}, {}
    for name in ("matches", "insertions"):
        for idx, rec in enumerate(data[name]):
            if name == "matches":
                row = rec
                layers = [row[1], 2 - row[1]]
                extra = [(0, 0), (0, 0)]
                ref = idx
            else:
                pos, where, kind, mask, power, slope = rec
                row = data["one_ring"][pos]
                assert power == data["bridge_orders"][row[0]][mask] and slope == row[-1] + power
                layers = [0, 1]
                extra = [(0, 0), (0, 0)]
                extra[where] = (kind, mask)
                ref = -1 - idx
            p = row[0]
            assert p in (0, 8) and row[4:9] == [0, 0, 1, 1, 1]
            a = (layers[0], row[2], *extra[0])
            b = (layers[1], row[3], *extra[1])
            shape, keep = canonical(a, b)
            left, n, suffix = skeleton(p, a)
            right, m, more = skeleton(p, b)
            left += bytes(row[12:12+n]) + suffix
            right += bytes(row[12+n:-1]) + more
            assert len(row) == 13 + n + m and len(left) + len(right) == 14
            key = rec[-1], *shape
            axes = groups.setdefault(key, {})
            assert sizes.setdefault(key, 24 // len(keep)) == 24 // len(keep)
            for c, u, v, reverse in keep:
                x, y = bytes(left[e] for e in u), bytes(right[e] for e in v)
                ray = c + (y + x if reverse else x + y)
                q, _ = axes.setdefault(ray, (p, ref))
                assert q == p
    canonical.cache_clear()
    relabel.cache_clear()
    skeleton.cache_clear()
    assert sum(len(v) * sizes[k] for k, v in groups.items()) == 316206 * 12
    return groups, sizes


PAIRS = tuple(combinations(range(6), 2))
ID = {k: v for v, p in enumerate(PAIRS) for k in (p, p[::-1])}
MASK = tuple(tuple(v for v, (i, j) in enumerate(PAIRS) if m >> i & m >> j & 1) for m in range(64))
MISSING = -10000


@lru_cache(4096)
def support(x, y):
    """Canonical coordinates. A bubble contributes a bridge and two edges."""
    fixed, rings, offset = [], [], 0
    for kind, attached, masks, parts in (x, y):
        fixed.extend((m, i + offset) for i, m in enumerate(masks))
        offset += len(masks)
        for gs in parts:
            rings.append((offset, gs))
            offset += len(gs) + 1
        if kind:
            if kind == 2:
                fixed.append((attached, offset))
                rings.append((offset + 1, (attached,)))
            else:
                rings.append((offset, tuple(1 << j for j in range(6) if attached >> j & 1)))
            offset += 3
    assert offset == 14 and len(rings) == 2
    return tuple(fixed), tuple(rings)


def vertices(shape, d, auxiliary=False):
    fixed, rings = support(*shape)
    # The auxiliary full mask supplies an exact height zero for every pair.
    # Without it the finite sentinel is used only for sums of up to six rays.
    assert (auxiliary and d[-1] == 0) or max(d) <= 18
    tops, masks = [], [(m, (i,), -1) for m, i in fixed]
    for k, (start, g) in enumerate(rings):
        tops.append(max(d[start:start + len(g) + 1]))
        for i in range(len(g)):
            m = 0
            for j in range(i + 1, len(g) + 1):
                m |= g[j - 1]
                if m.bit_count() >= 2:
                    masks.append((m, (start + i, start + j), k))
    if auxiliary:
        masks.append((63, (14,), -1))
    h = [MISSING] * 15
    for m, cols, ring in masks:
        val = d[cols[0]] if ring < 0 else d[cols[0]] + d[cols[1]] - tops[ring]
        for j in MASK[m]:
            if val > h[j]:
                h[j] = val
    return tuple(tops), tuple(h), masks


@lru_cache(None)
def forest(c, h):
    """All 125 rooted forests in (29.7), with no artificial full-mask term."""
    a, b = (max([0] + [h[ID[p, i]] - c[i - 2] for i in range(2, 6)]) for p in (0, 1))
    Q, W = 0, MISSING
    for edges, contacts in FORESTS:
        val = sum(h[r] - c[j] for r, j in edges)
        Q = max(Q, val)
        for f, g, i in contacts:
            W = max(W, val + h[f] + h[g] - c[i])
    return a, b, Q, max(W, Q + h[0])


def weights(key, ray, auxiliary=False):
    c, d = ray[:4], ray[4:]
    top, h, _ = vertices(key[1:], (*d, 0), auxiliary)
    return (*top, -min(c), *forest(tuple(c), h))


def feasible(key, rays, ws, ids, auxiliary=False):
    v = tuple(sum(rays[i][j] for i in ids) for j in range(18))
    expected = tuple(sum(ws[i][j] for i in ids) for j in range(7))
    got = weights(key, v, auxiliary)
    if got[:3] != expected[:3] or got[5] != expected[5]:
        return 0
    # A shared winner on either layer of K suffices for co-membership.
    return int(got[3:5] == expected[3:5]) + 2 * int(got[6] == expected[6])


def oriented():
    from itertools import product
    for parents in product(range(2, 6), repeat=4):
        end = []
        for i in range(2, 6):
            v = i
            for _ in range(4):
                v = parents[v-2]
            if v != parents[v-2]:
                break
            end.append(v)
        if len(end) == 4:
            yield tuple((ID[i, j], j-2) for i, j in enumerate(parents, 2) if i != j), tuple(
                (ID[1, i], ID[0, j], i-2) for i, j in enumerate(end, 2))


FORESTS = tuple(oriented())
assert len(FORESTS) == 125


# Columns are c[4], d[14], auxiliary d_I (optional), w, h[15].
def vec(plus=(), minus=()):
    row = {}
    for x in plus:
        row[x] = row.get(x, 0) + 1
    for x in minus:
        row[x] = row.get(x, 0) - 1
    return {k: v for k, v in row.items() if v}


def combi(*parts):
    row = {}
    for scale, part in parts:
        for k, v in part.items():
            row[k] = row.get(k, 0) + scale * v
    return {k: v for k, v in row.items() if v}


@lru_cache(None)
def active(c, h):
    a, b, Q, W = forest(c, h)
    rows = [{i: 1} for i in range(4) if c[i] == 0]
    marked = set()

    def ties(expressions):
        head = expressions[0]
        for expr in expressions:
            marked.update(i-20 for i in expr if i >= 20)
            if expr != head:
                rows.append(combi((1, expr), (-1, head)))
        return head

    energy = []
    for p, val in enumerate((a, b)):
        hits = [{}] if val == 0 else []
        for i in range(4):
            j = ID[p, i+2]
            if h[j] - c[i] == val:
                hits.append({20+j: 1, i: -1})
        energy.append(ties(hits))
    roots, mixed = [], []
    for edges, pairs in FORESTS:
        val = sum(h[r] - c[j] for r, j in edges)
        plus = tuple(20+r for r, j in edges)
        minus = tuple(j for r, j in edges)
        if val == Q:
            roots.append(vec(plus, minus))
        if val + h[0] == W:
            mixed.append(vec((*plus, 20), minus))
        for f, g, i in pairs:
            if val + h[f] + h[g] - c[i] == W:
                mixed.append(vec((*plus, 20+f, 20+g), (*minus, i)))
    T = combi((1, energy[0]), (1, energy[1]))
    D, V = ties(roots), ties(mixed)
    rows.append(combi((1, V), (-1, D), (-1, T), (-1,{19: 1})))
    unique = {tuple(sorted(r.items())):r for r in rows if r}
    return tuple(unique.values()), frozenset(marked), combi((2, T), (1, D), (1, vec(range(4))))


def rank_change(key, ray, w, auxiliary=False, restrict=True):
    """Exact sparse elimination. Optionally keep zero original lengths fixed."""
    shape = key[1:]
    c, d = ray[:4], ray[4:]
    d = (*d, 0)
    top, h, masks = vertices(shape, d, auxiliary)
    rows, used, dm = active(c, h)
    eqs = list(rows)
    if restrict:
        eqs.extend({i + 4: 1} for i, z in enumerate(d) if z == 0 and i < 14)
    cols = []
    for k, (start, g) in enumerate(support(*shape)[1]):
        maximizers = [i + 4 for i in range(start, start + len(g) + 1) if d[i] == top[k]]
        cols.append(maximizers[0])
        eqs.extend({j: 1, cols[-1]: -1} for j in maximizers[1:])
    for m, indices, k in masks:
        val = d[indices[0]] if k < 0 else sum(d[t] for t in indices)-top[k]
        for r in MASK[m]:
            if r in used and val == h[r]:
                eqs.append(vec((20+r,) if k < 0 else (20+r, cols[k]), [4+t for t in indices]))
    dm = combi((1, dm), (1, vec(cols)), (1-key[0],{19: 1}))
    basis = {}
    vec0 = (*ray, 0, w, *h)
    for row in [*eqs, dm]:
        assert not sum(vec0[i]*a for i, a in row.items()), (vec0, row)
        tmp = row
        while tmp:
            i = max(tmp)
            if i not in basis:
                basis[i] = tmp
                break
            tmp = combi((basis[i][i], tmp), (-tmp[i], basis[i]))
    return bool(tmp), 19 + int(auxiliary) + len(used) - len(basis) + int(bool(tmp))


def examine(groups, sizes):
    totals, same_cone = Counter(), Counter()
    pairs, dimensions, families = Counter(), Counter(), Counter()
    examples = {}
    common = Counter()
    fixed_label = Counter()
    for key, members in groups.items():
        m = key[0]
        rows = sorted(members)
        size = sizes[key]
        labels = [members[r][0] for r in rows]
        counts = len(rows)
        mult = Counter((members[r][0], r[4:]) for r in rows)
        fixed_label[m, "max_repeats"] = max(fixed_label[m, "max_repeats"], max(mult.values()))
        fixed_label[m, "max_one_slot"] = max(fixed_label[m, "max_one_slot"], max(Counter(labels).values()))
        assert counts <= 6
        totals[m, counts] += size
        family = "insertions" if key[1][0] or key[2][0] else "matches"
        families[family, m, counts] += size
        if counts < 2:
            same_cone[m, 1] += size
            continue
        ws = [weights(key, v) for v in rows]
        assert ws == [weights(key, v, True) for v in rows]
        for (i, j, r, a, b, q, w), label in zip(ws, labels):
            assert i + j == m - 6 and r == 0 and q == 1 and w == 3
            assert (a, b) == ((1, 0) if label == 8 else (0, 1))
        largest = 1
        for k in range(2, counts + 1):
            for ids in combinations(range(counts), k):
                which = feasible(key, rows, ws, ids)
                assert which == feasible(key, rows, ws, ids, True)
                if k == 2:
                    common[m, which] += size
                if not which:
                    continue
                largest = k
                if k == 2 and which == 3:
                    i, j = ids
                    pair = tuple(x + y for x, y in zip(rows[i], rows[j]))
                    grows, dim = rank_change(key, pair, 2)
                    assert grows and dim >= 3, (key, pair, dim)
                    assert rank_change(key, pair, 2, True)[0]
                    pairs[m, labels[i] == labels[j]] += size
                    dimensions[m, dim] += size
                if m not in examples or k > len(examples[m]["rays"]):
                    examples[m] = dict(
                        shape=key[1:], orbit_size=size, rays=[list(rows[i]) for i in ids],
                        profiles=[labels[i] for i in ids], refs=[members[rows[i]][1] for i in ids],
                    )
            # Co-membership in one cone is hereditary under taking subsets.
            if largest < k:
                break
        same_cone[m, largest] += size
    return totals, same_cone, pairs, dimensions, families, examples, common, fixed_label


def compute(base=RESULTS):
    data = read_result(SOURCE, base)
    assert digest(data) == EXPECTED
    groups, sizes = collect(data)
    del data
    totals, same_cone, pairs, dimensions, families, examples, common, fixed_label = examine(groups, sizes)
    assert len(groups) == 139557
    assert sum(totals.values()) == sum(same_cone.values()) == sum(sizes.values())
    assert sum(pairs.values()) == sum(dimensions.values()) == 214152
    assert all(sum(c * totals[m, c] for c in range(1, 7)) == 12 * size
               for m, size in enumerate((57474, 102456, 105516, 50760), 8))
    assert sum(common[m, 3] for m in range(8, 12)) == sum(pairs.values())
    all_pairs = sum(n * k * (k - 1) // 2 for (_, k), n in totals.items())

    def table(histogram):
        return [[m, *(histogram[m, k] for k in range(1, 7))] for m in range(8, 12)]

    assert sum(common.values()) == all_pairs
    assert all(fixed_label[m, "max_repeats"] == 1 and not common[m, 2] for m in range(8, 12))
    result = dict(
        source=SOURCE, source_digest=EXPECTED,
        labelled_axes=sum(k * n for (_, k), n in totals.items()),
        labelled_graph_slope_groups=sum(sizes.values()), graph_slope_orbits=len(groups),
        histogram_columns=["slope", "1", "2", "3", "4", "5", "6"],
        axes_per_group=table(totals), maximum_in_a_common_cone=table(same_cone),
        axes_per_group_by_family=[[name, m, *(families[name, m, k] for k in range(1, 7))]
                                  for name in ("matches", "insertions") for m in range(8, 12)],
        pairs_before_filter=all_pairs, pairs_on_both_layers=sum(pairs.values()),
        common_columns=["slope", "disjoint", "T_only", "W_only", "both_layers"],
        common_faces=[[m, *(common[m, k] for k in range(4))] for m in range(8, 12)],
        marked_columns=["slope", "max_one_slot", "max_repeated_same_label"],
        fixed_label=[[m, fixed_label[m, "max_one_slot"], fixed_label[m, "max_repeats"]] for m in range(8, 12)],
        pair_columns=["slope", "same_mark", "different_marks"],
        compatible_pairs=[[m, pairs[m, True], pairs[m, False]] for m in range(8, 12)],
        dimension_columns=["slope", "restricted_face_dimension", "rank_increased"],
        rank_checks=[[*k, n] for k, n in sorted(dimensions.items())],
        augmented_fan_checked=True, pairs_after_pulling=0,
        largest_examples={str(m): v for m, v in sorted(examples.items())},
    )
    support.cache_clear()
    active.cache_clear()
    forest.cache_clear()
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS, help="both source and result directory")
    args = parser.parse_args()
    report = compute(args.out)
    save_result("multiplicity6r.json", report, args.out)
    print({key: v for key, v in report.items() if key not in ("largest_examples", "rank_checks")})



