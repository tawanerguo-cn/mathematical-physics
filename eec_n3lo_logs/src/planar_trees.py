"""A five-real-edge K3,3 subdivision in every selected double tree.

Keep the original trees and both current roots distinct. To obtain the
certificate one may prune all real lines except five, then suppress degree
two vertices on the two remaining Steiner trees. No generator of the soft
graphs, or result from their classification, is needed to test the pairs.
"""
import argparse
from collections import Counter
from functools import lru_cache
from itertools import combinations
from pathlib import Path

from common import RESULTS, digest, read_result, save_result
from trees8 import read_profiles, recover, slope


def cherries(tree, mask):
    """The unique pendant pairs of an unrooted binary five-leaf restriction."""
    assert mask.bit_count() == 5
    pairs = set()
    for branch in tree:
        x = mask & branch
        if x.bit_count() == 2:
            pairs.add(x)
        elif x.bit_count() == 3:
            pairs.add(mask ^ x)
    u, v = sorted(pairs)
    assert not (u & v)
    return mask ^ u ^ v, u, v


def witness(tree1, tree2, mask):
    a, x, y = cherries(tree1, mask)
    b, z, w = cherries(tree2, mask)
    return a == b and all((p & q).bit_count() == 1 for p in (x, y) for q in (z, w))


def signature(tree, masks):
    """Five bit planes, encoding the single leaf (3) and its matching (2)."""
    values = [0] * 5
    for j, mask in enumerate(masks):
        one, u, v = cherries(tree, mask)
        # Rank among the five. For the other four, record the partner of the first.
        r = (mask & (one - 1)).bit_count()
        rest = mask ^ one
        first = rest & -rest
        partner = (u if u & first else v) ^ first
        k = (rest & (partner - 1)).bit_count() - 1
        assert 0 <= r < 5 and 0 <= k < 3
        for p, q in enumerate((r & 1, r & 2, r & 4, k & 1, k & 2)):
            if q:
                values[p] |= 1 << j
    return sum(x << (j * len(masks)) for j, x in enumerate(values))


def support(s1, s2, n):
    a = s1 ^ s2
    return ((a >> (3*n)) | (a >> (4*n))) & ~(a | (a >> n) | (a >> (2*n))) & ((1 << n) - 1)


class Check:
    def __init__(self, profile):
        e, z = profile
        n = len(e)
        moving = sum(1 << k for k in (0, 1) if e[k])
        assert moving in (1, 2, 3)
        available = ((1 << n) - 1) ^ moving
        self.available = available
        subsets = [sum(1 << i for i in q) for q in combinations(range(n), 5)]
        self.masks = tuple(m for m in sorted(subsets) if m & moving == 0)
        self.size = len(self.masks)
        self.code = {}
        self.totals = Counter()
        self.hits = Counter()
        self.examples = {}
        self.cores = set()
        self.other_cores = set()
        self.profile = profile
        self.moving = moving
        # The two deepest unmeasured leaves form the natural tripod test.
        rest = [j for j in range(n) if available >> j & 1]
        self.softest = sum(1 << j for j in rest if e[j] == max(e[k] for k in rest))
        self.prefer = sum(1 << j for j, mask in enumerate(self.masks)
                          if (mask & self.softest).bit_count() == 2)
        self.neither = sum(1 << j for j, mask in enumerate(self.masks) if not mask & 3)
        self.no_marks = Counter()

    def side(self, raw):
        rec = self.code.get(raw)
        if rec is not None:
            return rec
        m = self.available
        key = bytes(sorted({b & m for b in raw if (b & m).bit_count() >= 2 and b & m != m}))
        assert len(key) == m.bit_count() - 2
        rec = self.reduced(key)
        self.code[raw] = rec
        return rec

    @lru_cache(None)
    def reduced(self, tree):
        return tree, signature(tree, self.masks)

    def add(self, left, right):
        x, u = self.side(left)
        y, v = self.side(right)
        key = x + y if x <= y else y + x
        self.cores.add(key)
        bits = support(u, v, self.size)
        assert bits, (self.profile, list(left), list(right))
        bare = bits & self.neither
        assert bare
        self.no_marks[bare.bit_count()] += 1
        preferred = bits & self.prefer
        if not preferred:
            self.other_cores.add(key)
        candidates = (bare & preferred) or bare
        mask = self.masks[(candidates & -candidates).bit_length() - 1]
        self.hits[mask] += 1
        k = bits.bit_count(), preferred.bit_count()
        self.totals[k] += 1
        if k not in self.examples:
            assert all(witness(left, right, m) == bool(bits >> j & 1) for j, m in enumerate(self.masks))
            self.examples[k] = (list(left), list(right), mask, cherries(left, mask), cherries(right, mask))

    def finish(self):
        out = dict(profile=self.profile, slope=int(slope(self.profile)[0]), moving=self.moving,
                   total=sum(self.totals.values()), cores=len(self.cores),
                   histogram=[[*k, v] for k, v in sorted(self.totals.items())],
                   selected=sorted(self.hits.items()), masks=self.masks, softest=self.softest,
                   neither=sorted(self.no_marks.items()),
                   extra=sum(v for (_, q), v in self.totals.items() if not q),
                   extra_cores=len(self.other_cores),
                   examples=[[*k, *t] for k, t in sorted(self.examples.items())])
        self.reduced.cache_clear()
        self.code.clear()
        return out


def batches(rows, limit=70000):
    group = []
    size = 0
    for row in rows:
        if size and size + row[2] > limit:
            yield group
            group, size = [], 0
        group.append(row)
        size += row[2]
    if group:
        yield group


def trees_eight(base, progress):
    profiles = read_profiles(8, base)
    report = read_result("trees8.json.gz", base)["8"]
    rows = report["matches"]
    assert report["profiles_digest"] == digest(profiles) and report["match_digest"] == digest(rows)
    by_id = {}
    for tag in sorted({row[0] for row in rows}):
        ck = Check(profiles[tag])
        subset = [row for row in rows if row[0] == tag]
        for pack in batches(subset):
            seen = [0] * len(pack)
            for j, *trees in recover(pack, profiles):
                seen[j] += 1
                ck.add(bytes(trees[:6]), bytes(trees[6:]))
            assert seen == [row[2] for row in pack]
        item = ck.finish()
        assert item["total"] == sum(row[2] for row in subset)
        by_id[str(tag)] = item
        if progress:
            print(tag, item["total"], item["cores"], item["extra"], item["extra_cores"],
                  item["neither"], flush=True)
    assert sum(q["total"] for q in by_id.values()) == report["binary"] == 7520940
    return dict(records=len(rows), digest=digest(rows), by_id=by_id)


def trees_seven(base):
    profiles = read_profiles(7, base)
    rows = read_result("tree_fibre.json.gz", base)["7"]["matches"]
    assert len(rows) == 13500 and {r[0] for r in rows} == {6, 76}
    out = {}
    for tag in (6, 76):
        ck = Check(profiles[tag])
        for r in rows:
            if r[0] == tag:
                ck.add(bytes(r[1:6]), bytes(r[6:11]))
        out[str(tag)] = ck.finish()
        assert out[str(tag)]["total"] == 6750
    return dict(records=len(rows), digest=digest(rows), by_id=out)


def trees_six():
    # The fixed extra slope at fourth order, included for comparison.
    from routes import yskeleton
    from graphs import shape

    ncuts = Counter()
    count = 0
    hist = Counter()
    example = None
    for n, _, flag, pos, left, right, _ in yskeleton():
        ncuts[n] += 1
        if n != 6:
            continue
        a, b = (sorted(shape(x)[0]) for x in (left, right))
        assert len(a) == len(b) == 4
        active = [63 ^ (1 << i) for i in (0, 1) if witness(a, b, 63 ^ (1 << i))]
        assert active
        hist[len(active)] += 1
        count += 1
        if example is None:
            example = (a, b, active)
    assert ncuts == {4: 135, 5: 405, 6: 405} and count == 405
    return dict(cuts=sorted(ncuts.items()), selected=sorted(hist.items()), example=example)


def compute(base=RESULTS, progress=False):
    six, seven = trees_six(), trees_seven(base)
    return {"6": six, "7": seven, "8": trees_eight(base, progress)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    data = compute(args.out, progress=True)
    name = "planar_trees.json.gz"
    if args.check:
        assert digest(data) == digest(read_result(name, args.out))
    else:
        save_result(name, data, args.out)
    print(digest(data), flush=True)
