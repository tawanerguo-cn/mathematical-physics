"""Section 84b. Coordinate comparisons and exact projected ranks in sections 82 and 84."""
import argparse
from collections import Counter, defaultdict
from itertools import combinations
from math import comb
from pathlib import Path

from common import RESULTS, digest, read_result, save_result
from loops3_match import ALL, LIMIT, below, groups, trees
from multiplicity5 import SOURCE, action

FIVE = "multiplicity5.json.gz"
THETA = "multiplicity6t.json.gz"


def independent(a, b, c):
    """Rank of (1,v) for v=a,b,c is three iff the two differences span a plane."""
    u = [x - y for x, y in zip(b, a, strict=True)]
    v = [x - y for x, y in zip(c, a, strict=True)]
    j = next(i for i, t in enumerate(u) if t)
    return any(u[j] * t != v[j] * s for s, t in zip(u, v, strict=True))


def check(axes, m, size, hist):
    """Each axis contains alpha, beta and all original lengths, in a common order."""
    assert len(set(axes)) == len(axes)
    for v, w in combinations(axes, 2):
        if v[:2] == w[:2]:
            diff = [a - b for a, b in zip(v[2:], w[2:], strict=True)]
            assert min(diff) < 0 < max(diff), (m, v, w)
            hist[m, "same"] += size
        else:
            hist[m, "other"] += size
    for x, y, z in combinations(axes, 3):
        assert independent(x, y, z), (m, x, y, z)
        hist[m, "same_triples" if x[:2] == y[:2] == z[:2] else "mixed_triples"] += size


def five(base):
    data = read_result(SOURCE, base)
    previous = read_result(FIVE, base)
    assert digest(data) == previous["source_digest"]
    # Section 82 proves that at fixed m and measured soft leg, j is unique.
    # Its only repeated (p,j) keys are K and P. Check the complete multiplicity
    # histogram for n>=2 after restoring the action of each block stabilizer.
    blocks = {}
    for index, (kind, ns, root, loc, d, top) in enumerate(data["blocks"]):
        if kind not in ("K", "P"):
            continue
        ns, loc = tuple(ns), tuple(loc)
        lifts = sorted({tuple(d[i] for i in cols)
                        for permutation, cols in action(kind, ns, root)
                        if tuple(permutation[t] for t in loc) == loc})
        assert tuple(d) == lifts[0]
        blocks[index] = (kind, ns, root, loc), lifts
    fixed = defaultdict(list)
    for index, name, i, j, extra, m in data["matches"]:
        if index not in blocks:
            continue
        shape, lifts = blocks[index]
        assert name == shape[0] and not extra
        left, ring = below(groups(shape[-1]), False)[i]
        right, other = trees(ALL, False)[j]
        assert not ring and not other
        bridges = tuple(LIMIT[k] for k in left + right)
        for d in lifts:
            assert len(d) + len(bridges) == 15
            fixed[m, shape, left, right].append((1, 0, *d, *bridges))
    distribution, hist = Counter(), Counter()
    for (m, *_), rows in fixed.items():
        if len(rows) > 1:
            distribution[m, len(rows)] += 1
            check(rows, m, 6, hist)
    assert distribution == Counter({(int(m), int(n)): count
                                    for m, row in previous["fixed_label_axes"].items()
                                    for n, count in row.items() if int(n) > 1})
    for key, row in previous["labelled_axes"].items():
        m = int(key)
        all_pairs, triples = (sum(comb(int(n), k) * count for n, count in row.items())
                              for k in (2, 3))
        assert hist[m, "same"] == 6 * sum(previous["same_role_pairs"][key].values())
        hist[m, "other"] = previous["opposite_role_pairs"][key]
        assert hist[m, "same"] + hist[m, "other"] == all_pairs
        # Two binary tags only. A dependence would kill the singleton's
        # coefficient first, then contradict distinctness of the same-tag pair.
        assert hist[m, "mixed_triples"] == 0
        hist[m, "mixed_triples"] = triples - hist[m, "same_triples"]
        assert hist[m, "mixed_triples"] >= 0
    return hist, sum(distribution.values()), {SOURCE: digest(data), FIVE: digest(previous)}


def theta(base):
    previous = read_result(THETA, base)
    hist = Counter()
    for paths, left, right, m, size, rows, cert in previous["records"]:
        # [source, matched, alpha, beta, Q, U, four c's, fourteen d's].
        # Include every unmatched f ray. The auxiliary length is zero on all.
        assert len(cert) == comb(len(rows), 2)
        axes = []
        for row in rows:
            assert len(row) == 24 and row[2:4] in ([1, 0], [0, 1], [1, 1])
            assert m == 1 + 2*sum(row[2:4]) + sum(row[4:10])
            axes.append((*row[2:4], *row[10:]))
        check(axes, m, size, hist)
    counts = Counter()
    for m, kind, *classes in previous["full"]["pairs"]:
        counts[m, "same" if kind == 0 else "other"] += sum(classes)
    for m, n, n1, n2, n12, orbits, size in previous["full"]["groups"]:
        counts[m, "all_triples"] += size * comb(n, 3)
        counts[m, "same_triples"] += size * sum(comb(k, 3) for k in (n1, n2, n12))
    for m, *_ in previous["full"]["order"]:
        for category in ("same", "other", "same_triples"):
            assert hist[m, category] == counts[m, category]
        assert hist[m, "mixed_triples"] == counts[m, "all_triples"] - counts[m, "same_triples"]
    return hist, len(previous["records"]), {THETA: digest(previous)}


def table(hist, slopes):
    return [[m, *(hist[m, key] for key in ("same", "other", "same_triples", "mixed_triples"))]
            for m in slopes]


def compute(base=RESULTS):
    f, n5, s5 = five(base)
    t, nt, st = theta(base)
    assert n5 == 11430 and nt == 32988
    return dict(source_digests={**s5, **st},
                columns=["m", "same_mark_pairs", "other_pairs", "same_mark_triples", "mixed_triples"],
                five=table(f, (8, 9, 10, 11)), theta_full=table(t, (8, 9, 10, 11, 14)),
                five_fixed_pj_repeated_groups=n5, theta_full_repeated_orbits=nt,
                same_mark_lengths_incomparable=True, any_three_labels_independent=True,
                five_mixed_triples_by_binary_tags=True, theta_includes_unmatched_f=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS, help="input and output directory")
    args = parser.parse_args()
    report = compute(args.out)
    save_result("multiplicity_pair.json", report, args.out)
    print(report)
