"""Compare the two-soft eight-leg fibre with the 56 labelled Y placements.

All masks here use the lab order (p1,p2,A,B,x,y,j,k).  In particular the
last four positions are NOT in the order returned by double_routes.cuts.
The two measured labels stay fixed.  The pair of trees is unordered.
"""
import argparse
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, permutations, product
from pathlib import Path

from common import RESULTS, digest, read_result, save_result
import double_routes as dr
from trees8 import read_profiles, recover, slope

P, Q, A, B, X, Y, J, K = (1 << i for i in range(8))
MARK, SOFT, N = P | Q, X | Y, J | K
HARD = A | B | N
ALL = 255
TARGET = 1655
FAMILIES = ("46", "50", "remote_join", "collinear_join", "remote_near", "bridge_near")


def ordered(a, b):
    return (a, b) if a <= b else (b, a)


def degrees(profile):
    e, z = profile
    return [min((e[i]+e[j]+z[i][j] for i, j in combinations(range(8), 2)
                 if m >> i & 1 and m >> j & 1), default=-1) for m in range(256)]


def max_masks(key, d):
    # Keep inclusion-maximal sets separately at each order, including the root.
    parents = [[], [], [], []]
    out = []
    for m in sorted({ALL, *key[0], *key[1]}, reverse=True):
        if not any(m & u == m for u in parents[d[m]]):
            parents[d[m]].append(m)
            out.append(m)
    return tuple(reversed(out))


def stabilizer(profile):
    e, z = profile
    group = []
    for v in permutations(range(2, 8)):
        p = (0, 1) + v
        if all(e[i] == e[p[i]] and z[i][j] == z[p[i]][p[j]]
               for i in range(8) for j in range(8)):
            group.append(p)
    assert len(group) == 8
    return group


def perm_tables(group):
    return [bytes(sum(1 << p[i] for i in range(8) if m >> i & 1) for m in range(256))
            for p in group]


def row_action(rows, group, maps):
    def bit(i, j):
        i, j = max(i, j), min(i, j)
        return 1 << (i * (i - 1) // 2 + j)

    index = {tuple(row[11:]): k for k, row in enumerate(rows)}
    assert len(index) == len(rows)
    out = []
    for p, table in zip(group, maps):
        flags = [(bit(i, j), bit(p[i], p[j])) for i, j in combinations(range(8), 2)]
        action = []
        for row in rows:
            k = index[tuple(sorted(table[m] for m in row[11:]))]
            assert rows[k][:3] == row[:3]
            assert rows[k][3] == sum(b for a, b in flags if row[3] & a)
            assert [rows[k][p[i]+2] for i in range(2, 8)] == row[4:10]
            action.append(k)
        out.append(action)
    return out


def permuter(maps):
    @lru_cache(None)
    def one(tree, i):
        return tuple(sorted(maps[i][v] for v in tree))

    def transform(key, i):
        return ordered(one(key[0], i), one(key[1], i))

    return transform


def masks_from_side(side, d):
    """Root a stored 46/50 cut and compare the order of every virtual line."""
    root, vertices, internal, at = side
    assert len(at) == 8 and len(internal) == len(vertices) - 1 == 6
    graph = {i: [] for i in vertices}
    for i, j, value in internal:
        graph[i].append((j, -value))
        graph[j].append((i, -value))
    leaves = Counter()
    for v, bit in zip(at, (P, Q, A, B, J, K, X, Y)):
        leaves[v] += bit
    masks = []

    def visit(v, parent):
        m = leaves[v]
        for w, value in graph[v]:
            if w != parent:
                u = visit(w, v)
                assert not m & u and d[u] == value
                masks.append(u)
                m |= u
        return m

    assert visit(root, None) == ALL and len(set(masks)) == 6
    return tuple(sorted(masks))


def legacy(base, d, transform, size):
    """Read the actual accepted words, without inferring coverage from counts."""
    styles = {dr.code(v): v for v in dr.styles()}
    assert len(styles) == 56
    seen, stats, labels = {}, {}, set()
    for section, name in (("46", "double_routes"), ("50", "shared_routes")):
        saved = read_result(name + ".json.gz", base)
        freq = Counter()
        for code, place, left, right, words in saved["labels"]:
            labels.add(code)
            wanted = {word for word, i in words if saved["witnesses"][i]["n"] == 8}
            graph = dr.graph(styles[code], place, left, right)
            for word, sides, c, across in dr.cuts(graph):
                if word not in wanted:
                    continue
                wanted.remove(word)
                assert c == [0, 0, 1, 1, 1, 1] and len(across) == 6
                key = ordered(*(masks_from_side(side, d) for side in sides))
                images = {transform(key, i) for i in range(size)}
                freq[len(images)] += 1
                for v in images:
                    assert seen.setdefault(v, section) == section
            assert not wanted
        assert sum(freq.values()) == saved["totals"]["8"]
        stats[section] = dict(records=sum(freq.values()), by_orbit_size=dict(freq),
                              labelled_pairs=sum(v == section for v in seen.values()),
                              labels_digest=digest(saved["labels"]))
    reps = {styles[code] for code in labels}
    flip = {(b, c, a, f, n, y, x) for a, f, b, c, n, x, y in reps}
    assert len(reps) == 29 and reps | flip == set(styles.values())
    return seen, stats


@lru_cache(None)
def delete_marks(tree):
    return tuple(sorted({v & ~MARK for v in tree
                         if (v & ~MARK).bit_count() >= 2 and (v & ~MARK) != ALL ^ MARK}))


@lru_cache(None)
def positions(tree):
    # Follow each marked leaf upwards to the first edge with non-marked leaves.
    return tuple(min(m for m in tree if m & p and m & ~MARK) & ~MARK for p in (P, Q))


def local_class(key):
    """Inverse description using only the two trees, independent of Y templates."""
    a, b = map(positions, key)
    labels = [z for z in (*a, *b) if z in (J, K)]
    assert set(labels) == {J, K}
    assert all(a[i] in (J, K) or b[i] in (J, K) for i in range(2))
    cherry = sum(MARK in tree for tree in key)
    assert cherry <= 1
    if len(labels) == 2:
        return "remote_join" if cherry else "covered"
    assert len(labels) == 3
    side = 0 if a[0] == a[1] else 1
    same, other = (a, b) if side == 0 else (b, a)
    h, = set(same)
    assert h in (J, K) and other.count(N ^ h) == 1
    tree = key[side]
    assert h | MARK in tree
    if cherry:
        assert MARK in tree
        return "collinear_join"
    i = other.index(N ^ h)
    bridge = (P, Q)[i]
    assert sum((h | p) in tree for p in (P, Q)) == 1
    return "bridge_near" if h | bridge in tree else "remote_near"


def cores():
    sets = [m for m in range(1, HARD) if m & HARD == m and m.bit_count() >= 2]
    data = [t for t in combinations(sets, 2) if t[0] & t[1] in (0, *t)]
    assert len(data) == 15 and sum(N in t for t in data) == 3
    return data


def scaffolds():
    """The 810 six-leaf pairs after deleting p1,p2; 0 is the side of U_N."""
    trees = cores()
    for left, right, place, center, xy in product(
            [v for v in trees if N in v], trees, (J, K, N), "NAB", ((X, Y), (Y, X))):
        anchor = {"N": place, "A": A, "B": B}
        # The center lies on the same side as precisely one Y endpoint.
        port = dict(zip((i for i in "NAB" if i != center), xy))
        port[center] = SOFT
        s = int(center != "N")
        side = {i: (s if center == i else 1 - s) for i in "NAB"}
        pair = []
        for side_id, core in enumerate((left, right)):
            masks = []
            for h in core:
                extra = sum(port[i] for i, a in anchor.items()
                            if h != a and h & a == a and side[i] == side_id)
                masks.append(h | extra)
            masks.extend(a | port[i] for i, a in anchor.items() if side[i] == side_id)
            if side_id == s:
                masks.append(SOFT)
            assert len(set(masks)) == len(masks) == 4
            pair.append(tuple(sorted(masks)))
        # A remote endpoint is specified by the side and the subtree below it.
        sites = []
        for i in "AB":
            for k, sign in enumerate("+-"):
                m = anchor[i] | (port[i] if side[i] == k else 0)
                sites.append((side[i], m, i + sign))
        for i in "NAB":
            sites.append((s, port[i], i))
            if i != "N" and side[i] != s:
                sites.append((side[i], port[i], i))
        assert len({(u, v) for u, v, _ in sites}) == len(sites) == (9 if s == 0 else 8)
        yield tuple(pair), sites, center, (A | B) in left and (A | B) in right


@lru_cache(None)
def insert(tree, a, b, order):
    """Place p1 above subtree a and p2 above b; order=3 gives sibling marks."""
    def augment(m):
        return (m | (P if m != a and m & a == a else 0)
                | (Q if m != b and m & b == b else 0))

    extra = ((MARK if order == MARK else order | a, MARK | a) if a == b
             else (augment(a) | P, augment(b) | Q))
    return tuple(sorted([*(augment(m) for m in tree), *extra]))


def put(pair, first, second, order=0):
    assert (order != 0) == (first[0] == second[0] or first[1] == second[1])
    return ordered(*(insert(t, a, b, order) for t, a, b in zip(pair, first, second)))


def extensions(pair, sites):
    for j, k in ((J, K), (K, J)):
        for side, u, name in sites:
            first = [j, j]
            first[side] = u
            for other, v, second_name in sites:
                second = [k, k]
                second[other] = v
                # Same position on the same side has two orders in sections 46/50.
                orders = (P, Q) if (side, u) == (other, v) else (0,)
                family = "46" if {name[0], second_name[0]} == {"A", "B"} else "50"
                for order in orders:
                    yield (put(pair, first, second, order), family, name, second_name)
            second = [k, k]
            second[side] = u
            yield (put(pair, first, second, MARK), "remote_join", name, "")
            second = [j, j]
            second[side] = k
            for remote in (P, Q):
                a, b = (first, second) if remote == P else (second, first)
                for order, tag in ((MARK, "collinear_join"), (remote, "remote_near"),
                                   (MARK ^ remote, "bridge_near")):
                    yield (put(pair, a, b, order), tag, name, "")


def powers(tree, d):
    # Includes the diagonal of the Green kernel when i is an unmarked leg.
    share = (0, 0, 0, 0, 1, 1, 1, 1)
    return tuple(max([0] + [d[v] - share[j] for v in tree if v >> i & 1
                            for j in range(2, 8) if v >> j & 1]) for i in range(8))


def sample_keys():
    # Same six-leaf pair and same remote site A+ for all four extra cases.
    pair = ((12, 48, 192, 240), (20, 40, 60, 192))
    return {
        "remote_join": put(pair, [J, A], [K, A], MARK),
        "collinear_join": put(pair, [J, A], [J, K], MARK),
        "remote_near": put(pair, [J, A], [J, K], P),
        "bridge_near": put(pair, [J, A], [J, K], Q),
    }


def compute(base=RESULTS):
    profiles = read_profiles(8, base)
    source = read_result("trees8.json.gz", base)["8"]
    assert source["profiles_digest"] == digest(profiles)
    assert {r[0] for r in source["matches"] if all(profiles[r[0]][0][:2])} == {TARGET}
    profile = profiles[TARGET]
    assert profile[0] == [1, 1, 0, 0, 1, 1, 0, 0] and slope(profile) == (11, 1, 1)
    ids = [i for i, r in enumerate(source["matches"]) if r[0] == TARGET]
    rows = [source["matches"][i] for i in ids]
    assert len(rows) == 664
    assert all(v[1] == v[2] and v[4:11] == [0, 0, 1, 1, 1, 1, 1] for v in rows)
    d = degrees(profile)
    assert [m for m, h in enumerate(d) if h == 3] == [MARK]
    assert all(powers(v[11:], d) == (1,) * 8 for v in rows)
    direct = [max(d[m] for m in v[11:] if m & MARK == MARK) for v in rows]
    group = stabilizer(profile)
    tables = perm_tables(group)
    transform = permuter(tables)
    translate = row_action(rows, group, tables)

    record = {}
    trees = set()
    for i, *pair in recover(rows, profiles):
        assert len(pair) == 12
        key = (tuple(pair[:6]), tuple(pair[6:]))
        assert key[0] <= key[1] and key not in record
        assert max_masks(key, d) == tuple(rows[i][11:])
        record[key] = i
        trees.update(key)
    assert len(record) == sum(v[2] for v in rows) == 220860
    assert all(powers(t, d)[:2] == (1, 1) for t in trees)
    old, old_stats = legacy(base, d, transform, len(group))
    assert old.keys() <= record.keys()

    by_row = [Counter() for _ in rows]
    center_dist = defaultdict(Counter)
    site_dist = defaultdict(Counter)
    h_dist = defaultdict(Counter)
    split = Counter()
    shape_of = {}
    symmetric = set()
    reduced = set()
    for pair, sites, center, both_ab in scaffolds():
        reduced_key = ordered(*pair)
        assert reduced_key not in reduced
        reduced.add(reduced_key)
        for key, family, position, other in extensions(pair, sites):
            assert key in record and key not in shape_of
            assert ordered(*(delete_marks(v) for v in key)) == reduced_key
            known = family in ("46", "50")
            assert old.get(key) == (family if known else None)
            assert local_class(key) == ("covered" if known else family)
            shape_of[key] = family
            k = record[key]
            by_row[k][family] += 1
            center_dist[family][center] += 1
            h_dist[family][direct[k]] += 1
            split[family] += 1
            if not known:
                site_dist[family][position] += 1
            if center == "N" and both_ab and position == "N" and other in ("", "N"):
                symmetric.add(key)
    assert shape_of.keys() == record.keys() and len(reduced) == 810
    assert [split[k] for k in FAMILIES] == [43200, 83160, 13500, 27000, 27000, 27000]
    assert all(sum(v.values()) == rows[i][2] for i, v in enumerate(by_row))

    # A sibling pair in a collinear triple and the two serial refinements
    # correspond to two different reduced-mask rows, with different used bits.
    masks = {tuple(r[11:]): i for i, r in enumerate(rows)}
    paired = []
    row_types = Counter()
    for i, cnt in enumerate(by_row):
        tag = "+".join(k for k in FAMILIES if cnt[k])
        row_types[tag] += 1
        if cnt["collinear_join"]:
            j = masks[tuple(v for v in rows[i][11:] if v != MARK)]
            n = rows[i][2]
            assert cnt == Counter(collinear_join=n)
            assert by_row[j] == Counter(remote_near=n, bridge_near=n)
            assert rows[i][3] != rows[j][3]
            paired.append((ids[i], ids[j]))
    assert len(paired) == len({v for _, v in paired}) == 136
    assert row_types["remote_near+bridge_near"] == 136 and row_types["remote_join"] == 68

    # Here labels 0 and 1 are fixed, even if the two weights eventually agree.
    pending = set(record)
    reps = []
    orbit_counts = defaultdict(Counter)
    while pending:
        key = pending.pop()
        i = record[key]
        orbit = set()
        fixed = []
        for j, p in enumerate(group):
            image = transform(key, j)
            assert shape_of[image] == shape_of[key] and translate[j][i] == record[image]
            orbit.add(image)
            if image == key:
                fixed.append(p)
        assert (orbit - {key}) <= pending
        pending.difference_update(orbit)
        assert len(fixed) * len(orbit) == len(group)
        assert len(fixed) == 1 + int(key in symmetric)
        if len(fixed) == 2:
            assert fixed[1] == (0, 1, 3, 2, 5, 4, 6, 7)
        sample = min(orbit)
        category = shape_of[key]
        reps.append((FAMILIES.index(category), len(orbit), ids[record[sample]], *sample[0], *sample[1]))
        orbit_counts[category][len(orbit)] += 1
    assert len(reps) == 27648 and sum(v[1] for v in reps) == len(record)
    assert sum(len(v) for v in (record, symmetric)) == len(group) * len(reps)
    examples = {}
    for family, key in sample_keys().items():
        assert shape_of[key] == family
        examples[family] = dict(masks=key, match=ids[record[key]], d=[[d[m] for m in t] for t in key])

    return {
        "profile_id": TARGET, "profile": profile,
        "lab_order": ["p1", "p2", "A", "B", "x", "y", "j", "k"],
        "matches_digest": digest(rows), "legacy": old_stats,
        "totals": dict(matched_rows=len(rows), labelled_pairs=len(record), old_pairs=len(old),
                       extra_pairs=len(record) - len(old), six_leg_pairs=len(reduced),
                       fixed_by_AB_xy=len(symmetric), orbits=len(reps),
                       old_orbits=sum(v[0] < 2 for v in reps)),
        "stabilizer": group, "classes": FAMILIES, "by_class": dict(split),
        "by_center": dict(center_dist), "by_remote_site": dict(site_dist),
        "by_h12": dict(h_dist), "orbits_by_size": dict(orbit_counts),
        "row_types": dict(row_types), "examples": examples,
        "rows_format": ["index in trees8[8].matches", *FAMILIES],
        "rows": [[ids[i], *(cnt[k] for k in FAMILIES)] for i, cnt in enumerate(by_row)],
        "paired_collinear_rows": paired,
        "orbit_format": ["class index", "size", "index in trees8[8].matches", "6+6 proper masks"],
        "orbits": sorted(reps),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    args = parser.parse_args()
    data = compute(args.out)
    save_result("double_compare.json.gz", data, args.out)
    print(data["totals"])
    print(data["by_class"])
    print(data["row_types"])
