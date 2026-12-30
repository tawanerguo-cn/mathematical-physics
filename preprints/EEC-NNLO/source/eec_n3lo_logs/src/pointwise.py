"""Recompute the two positive substitutions and group the mismatches of §65."""

import argparse
from collections import Counter, defaultdict
from itertools import combinations, permutations
from pathlib import Path

from common import RESULTS, digest, read_result, save_result
from trees8 import inspect, read_profiles, slope, split


N = 8
J = tuple(range(2, N))
PAIRS = tuple(combinations(range(N), 2))
REMAINING = {j: (0, 1, *range(j + 1, N)) for j in J}


def graph(profile, masks):
    """The full bridge is present, so every off-diagonal height is finite."""
    e, lam = profile
    assert masks[-1] == 255 and lam[0][1] == 1
    theta = {(i, j): e[i] + e[j] + lam[i][j] for i, j in PAIRS}
    d = {}
    h = [[0] * N for _ in range(N)]
    for mask in masks:
        pairs = [(i, j) for i, j in PAIRS if mask >> i & mask >> j & 1]
        d[mask] = min(theta[pair] for pair in pairs)
        assert d[mask] >= 0
        for i, j in pairs:
            h[i][j] = h[j][i] = max(h[i][j], d[mask])
    assert d[255] == 0
    return tuple(sorted(d.items())), h


def substitute(h, energy, lab):
    """§52 in valuation coordinates. Include the marker terms on just one side."""
    g = [row[:] for row in h]
    t = [0] * N
    pivots = []
    for j in J:
        keep = REMAINING[j]
        active = keep if lab else keep[2:]
        x = energy[j] + max([t[j]] + [g[j][i] - energy[i] for i in active])
        pivots.append((j, x, t[j], g[j][:]))
        for i in keep:
            t[i] = max(t[i], t[j] + g[j][i] - x)
        for i, k in combinations(keep, 2):
            g[i][k] = g[k][i] = max(g[i][k], g[i][j] + g[j][k] - x)
    result = list(energy)
    for j, x, tj, row in reversed(pivots):
        keep = REMAINING[j]
        active = keep[2:] if lab else keep
        result[j] = x - max([tj] + [row[i] - result[i] for i in active])
    return tuple(result[2:]), sum(x for _, x, _, _ in pivots)


def classify(row, profiles):
    i, _, _, _, c, q, masks = split(row)
    e, _ = profiles[i]
    assert q == 1
    d, h = graph(profiles[i], masks)
    m, a, b = slope(profiles[i])
    assert a == e[0] and b == e[1] and m.denominator == 1
    original = tuple(e[2:])
    shares = tuple(c)
    inverse, sx = substitute(h, e, True)
    forward, sf = substitute(h, e[:2] + c, False)
    assert sx == sf == m - 1 - 2 * (a + b)
    assert (inverse == shares) == (original == forward)
    if original != forward:
        different = [(u, v) for u, v in zip(original, forward) if u != v]
        assert different == [(0, 1)]
    return (int(m), e[0], e[1]), d, original, forward, shares


def relabelings():
    for perm in permutations(J):
        p = (0, 1) + perm
        masks = tuple(sum(1 << p[j] for j in range(N) if mask >> j & 1)
                      for mask in range(256))
        yield masks, tuple(p.index(j) - 2 for j in J)


def coarse(record):
    label, graph_key, *_ = record
    return label, tuple(sorted((m.bit_count(), d) for m, d in graph_key))


def canonical(record, actions):
    label, graph_key, *vectors = record
    best = None
    images = set()
    for masks, inv in actions:
        g = tuple(sorted((masks[m], d) for m, d in graph_key))
        if best is None or g < best:
            best, images = g, set()
        if g == best:
            images.add(tuple(tuple(v[i] for i in inv) for v in vectors))
    return (label, best), images


def compute(base=RESULTS):
    profiles = read_profiles(N, base)
    source = read_result("trees8.json.gz", base)["8"]
    inspect(N, profiles, source)
    rows = source["matches"]
    data = [classify(row, profiles) for row in rows]
    bad = {i for i, (_, _, e, u, _) in enumerate(data) if e != u}
    shapes = {coarse(data[i]) for i in bad}
    actions = list(relabelings())
    table = defaultdict(dict)
    for i, record in enumerate(data):
        if coarse(record) in shapes:
            key, images = canonical(record, actions)
            table[key][i] = images

    groups = []
    seen = set()
    for (label, graph_key), bucket in sorted(table.items()):
        wrong = sorted(set(bucket) & bad)
        if not wrong:
            continue
        right = sorted(set(bucket) - bad)
        assert right
        # Include *every* isomorphism to the canonical masks, not just a witness.
        mist, = set().union(*(bucket[i] for i in wrong))
        good, = set().union(*(bucket[i] for i in right))
        em, ef, c = mist
        assert good == (ef, ef, c)
        j, = [i for i in J if em[i - 2] != ef[i - 2]]
        assert em[j - 2] == 0 and ef[j - 2] == 1
        seen.update(wrong)
        groups.append(dict(label=list(label), masks_d=[list(pair) for pair in graph_key],
                           c=list(c), mismatch_E=list(em), mapped_E=list(ef), leg=j,
                           mismatch_rows=wrong, pointwise_rows=right))
    assert seen == bad
    by_profile = Counter(rows[i][0] for i in bad)
    counts = dict(rows=len(rows), mismatch=len(bad), compatible=len(rows) - len(bad),
                  mismatch_binary=sum(rows[i][2] for i in bad),
                  compatible_binary=sum(rows[i][2] for i in range(len(rows)) if i not in bad),
                  classes=len(groups), pointwise_in_classes=sum(len(g["pointwise_rows"]) for g in groups))
    assert (counts["mismatch"], counts["classes"], counts["pointwise_in_classes"]) == (408, 38, 408)
    return dict(profile_digest=digest(profiles), match_digest=digest(rows), counts=counts,
                mismatch_profiles={str(i): n for i, n in sorted(by_profile.items())},
                classes=groups)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    args = parser.parse_args()
    result = compute(args.out)
    save_result("pointwise.json", result, args.out)
    print(result["counts"])
