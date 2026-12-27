"""Multiplicity and common faces of the five-particle moving rays of section 63."""

import argparse
import json
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations
from math import gcd
from pathlib import Path

from common import RESULTS, digest, read_result, save_result
from loops3_match import (
    ACTIVE,
    ALL,
    COEF,
    LIMIT,
    below,
    bits,
    flag,
    groups,
    physical_action,
    polynomials,
    trees,
)
from planar5 import SOURCE, cases

# Positions in each tuple are the abstract roles p,c,j,a,b'. Entries are
# physical labels. Both orders of a,b' are already present in section 63.
ROLES = tuple(
    (p, c) + tail
    for p, c in ((0, 1), (1, 0))
    for tail in ((2, 3, 4), (3, 2, 4), (4, 3, 2))
)
IDENTITY = ROLES[0]


@cache
def relabel(perm):
    return tuple(sum(1 << perm[i] for i in bits(m)) for m in range(32))


@cache
def action(kind, ns, root):
    return tuple(physical_action(kind, ns, root))


@cache
def branch(desc, perm):
    bridges, ring = desc
    mp = relabel(perm)
    r = tuple(mp[x] for x in ring)
    return tuple(sorted(mp[x] for x in bridges)), min(r, r[::-1])


def rank(rows):
    """Fraction-free row elimination with primitive integer rows."""
    pivots = {}
    for row in rows:
        for col, r in pivots.items():
            if row[col]:
                row = [r[col] * a - row[col] * b for a, b in zip(row, r, strict=True)]
                g = gcd(*row)
                if not g:
                    break
                row = [x // g for x in row]
        if any(row):
            i = next(k for k, x in enumerate(row) if x)
            assert i not in pivots
            pivots[i] = row
    return len(pivots)


@cache
def winning(kind, ns, root, loc, d, top):
    """Tree and tight forest complements, with masks in the true leaf labels."""
    n, _, tt, ff = polynomials(kind, ns, root)
    assert len(d) == n
    parts = groups(loc)
    val = lambda F: sum(d[i] for i in bits(F)) - top
    assert max(map(val, tt)) == 0
    treeset = frozenset(F for F in tt if val(F) == 0)
    row = set()
    for F, t in ff:
        mask = sum(parts[i] for i in bits(t))
        v = val(F)
        assert v <= LIMIT[mask]
        if v == LIMIT[mask]:
            row.add((F, mask))
    return treeset, frozenset(row)


@cache
def pair_matrix(shape, x, y):
    """At a common angular mixed term, delta(w)=delta(t) in (63.8)."""
    ta, fa = winning(*shape, *x)
    tb, fb = winning(*shape, *y)
    common = ta & tb
    if not common:
        return 0, 0, 0
    n = len(x[0])
    rows = []

    def add(mask, rhs=(0, 0, 0)):
        rows.append(
            [(mask >> i) & 1 for i in range(n)] + [-1, -rhs[0], -rhs[1] - rhs[2]]
        )

    for J in sorted(common):
        add(J)
    fl = 0
    for F, mask in sorted(fa & fb):
        fl |= ACTIVE[mask]
        add(F, COEF[mask])
    return len(common), fl, n + 3 - rank(rows)


def compute(base=RESULTS):
    data = read_result(SOURCE, base)
    refs = data["blocks"]
    raw = list(cases(data))
    assert len(raw) == sum(data["fixed_label_total"].values())

    @cache
    def big(idx, perm):
        kind, ns, root, loc, _, _ = refs[idx]
        ns = tuple(ns)
        seq = tuple(loc[perm.index(i)] for i in range(5))
        tag = min(tuple(up[t] for t in seq) for up, _ in action(kind, ns, root))
        return kind, ns, root, tag

    @cache
    def lifts(idx):
        kind, ns, root, loc = big(idx, IDENTITY)
        _, _, _, at, d, top = refs[idx]
        assert tuple(at) == loc
        bundle = sorted(
            {
                tuple(d[i] for i in edge_map)
                for up, edge_map in action(kind, ns, root)
                if tuple(up[t] for t in loc) == loc
            }
        )
        assert tuple(d) == bundle[0]
        return tuple((v, top) for v in bundle)

    @cache
    def sides(loc, name, i, j, perm):
        left = below(groups(loc), name == "same")[i]
        right = trees(ALL, name == "opposite")[j]
        return branch(left, perm), branch(right, perm)

    def topology(ref, perm):
        row, insert, _, slope = raw[ref]
        idx, name, i, j, _, _ = row
        shape = big(idx, perm)
        arms = sides(tuple(refs[idx][3]), name, i, j, perm)
        ext = () if not insert else (insert[0], insert[1], relabel(perm)[insert[2]])
        return slope, shape, arms, ext

    groups_by_key = defaultdict(list)
    extra = Counter()
    count = Counter()
    for i, (row, _, _, slope) in enumerate(raw):
        idx = row[0]
        z = topology(i, IDENTITY)
        for n, _ in enumerate(lifts(idx)):
            groups_by_key[z].append((i, n))
            count[slope] += 1
            if n:
                extra[slope] += 1
    assert {i for i in range(len(refs)) if len(lifts(i)) > 1} == set(range(5786, 5798))

    # Every fully labelled graph has at most one j for each choice of p.
    # Compare all other role choices with the identity, then use relabelling.
    also = defaultdict(Counter)
    for perm in ROLES[1:]:
        for i, (row, _, _, _) in enumerate(raw):
            z = topology(i, perm)
            if z in groups_by_key:
                assert perm[0] != 0 and perm[2] != 2
                also[z][perm] += len(lifts(row[0]))
    assert all(len(c) == 1 for c in also.values())

    hist = defaultdict(Counter)
    physical = defaultdict(Counter)
    orbit = defaultdict(Counter)
    pairs = defaultdict(Counter)
    crossed = Counter()
    checks = []
    distinct = Counter()
    for z, group in groups_by_key.items():
        m, shape, arms, ext = z
        k = len(group)
        other = sum(also.get(z, {}).values())
        hist[m][k] += 1
        orbit[m][sum(n == 0 for _, n in group)] += 1
        if other:
            crossed[m] += k * other
        # The six relabelled anchored tables count a graph twice iff it has both roles.
        physical[m][k + other] += 3 if other else 6
        if k == 1:
            continue
        assert not ext and shape[0] in ("K", "P")
        assert all(not ring for _, ring in arms)
        bridges = flag(arms[0][0] + arms[1][0])
        axes = [lifts(raw[i][0][0])[n] for i, n in group]
        assert len(set(axes)) == k
        common_pairs = set()
        for a, b in combinations(range(k), 2):
            n, fl, dim = pair_matrix(shape, axes[a], axes[b])
            if not n:
                pairs[m]["no_tree"] += 1
                continue
            # Simultaneous winning pj and cj give a common mixed W term. These
            # also supply the required T_p and T_c. Empty D and constant T_c win.
            fl |= bridges
            assert (fl & 6) == 6 and m == 9
            assert dim in (3, 4)
            common_pairs.add((a, b))
            pairs[m]["dim" + str(dim)] += 1
            distinct[fl] += 1
            checks.append([*group[a], *group[b], n, fl, dim])
        assert not any(
            all(pair in common_pairs for pair in combinations(triple, 2))
            for triple in combinations(range(k), 3)
        )

    for m, h in hist.items():
        assert sum(n * k for n, k in h.items()) == count[m]
        assert sum(n * k for n, k in physical[m].items()) == 6 * count[m]
        assert sum(pairs[m].values()) == sum(k * (k - 1) // 2 * n for k, n in h.items())
    obj = {
        "source_digest": digest(data),
        "fixed_label_orbits": orbit,
        "fixed_label_axes": hist,
        "fixed_label_total": count,
        "extra_from_automorphisms": extra,
        "labelled_axes": physical,
        "same_role_pairs": pairs,
        "common_flags": distinct,
        "opposite_role_pairs": {m: 3 * crossed[m] for m in hist},
        "joint_faces": checks,
    }
    return json.loads(json.dumps(obj))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path)
    parser.add_argument("--out", type=Path)
    cfg = parser.parse_args()
    result = compute(cfg.source or cfg.out or RESULTS)
    if cfg.out:
        save_result("multiplicity5.json.gz", result, cfg.out)
    print(
        json.dumps(
            {k: v for k, v in result.items() if k != "joint_faces"},
            indent=2,
            sort_keys=True,
        )
    )
    print(len(result["joint_faces"]), "common faces before pulling")
