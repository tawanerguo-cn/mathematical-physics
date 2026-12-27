"""Generate sufficient angle supports at the requested order.

Only the presence of a bridge is recorded; all scalar powers are independent.
The pair {1,2} is special. Its pure invariant is a monomial in angle and
energies and may also be retained as an extra free length. No maximal-rank
conclusion comes from dropping a nontrivial multiscale virtual block.
"""

from itertools import permutations, product
from functools import lru_cache
from collections import Counter
from pathlib import Path
import argparse
import time
import math
import graphs as gr
from common import digest, save_result, read_result, freeze, RESULTS


def subgroup(n):
    choices = []
    for l, s in product(permutations(range(2)), permutations(range(2, n))):
        perm = l + s
        choices.append(tuple(sum(1 << perm[j] for j in gr.bits(i)) for i in range(1 << n)))
    assert choices[0] == tuple(range(1 << n))
    return choices


def catalogue(n, k, base, reuse=True):
    path = f"order{k}_N{n}_banks.json.gz"
    if (base / path).exists() and reuse:
        return read_result(path, base)
    start = time.monotonic()

    def tick(*s):
        print("catalogue", k, n, round(time.monotonic() - start, 2), *s, flush=True)

    raw = gr.treeall(n)
    levels = []
    loops = set()
    stats = []
    for l in range(k + 3 - n):
        if l:
            raw = gr.extend(n - 1 + 2 * (l - 1), raw)
        tick("cubic", l, len(raw))
        here = set()
        retained = 0
        for g in sorted(raw):
            r = gr.graphN(g, n)
            if r is None:
                continue
            retained += 1
            e, p, m = gr.canonicalkey(r)
            here.add((e, m))
            loops.update(m)
        tick("labelled supports", l, len(here), "loops", len(loops))
        levels.append(here)
        stats.append([len(raw), retained, len(here)])
    mapping = subgroup(n)
    lut = {q: i for i, q in enumerate(sorted(loops))}
    bank = list(lut)
    transforms = []
    for i, q in enumerate(bank):
        per = []
        for m in mapping:
            other = gr.relabel(((), (), (q,)), m)[2][0]
            per.append(lut[other])
        transforms.append(per)
    tick("permutations of loops", len(bank))
    levels = [sorted((e, tuple(lut[x] for x in c)) for e, c in lvl) for lvl in levels]
    for lvl in levels:
        assert len(lvl) == len(set(lvl))
    rep = dict(k=k, n=n, stats=stats, levels=levels, bank=bank, transforms=transforms)
    tick("write bank", path)
    save_result(path, rep, base)
    return rep


def mainsets(n, k, base, reuse=True):
    path = f"order{k}_N{n}_support.json.gz"
    if (base / path).exists() and reuse:
        return read_result(path, base)
    catalogue0 = catalogue(n, k, base, reuse)
    times = time.monotonic()
    mapping = subgroup(n)
    lv, tu = freeze(catalogue0["levels"]), catalogue0["transforms"]
    count = 0
    idx = range(len(mapping))

    @lru_cache(None)
    def orbit(c):
        if not c:
            return c, idx
        vec = [tuple(sorted(tu[x][j] for x in c)) for j in idx]
        mm = min(vec)
        return mm, tuple(i for i, q in enumerate(vec) if q == mm)

    def canonical(e, c):
        loops, ids = orbit(c)
        return min(tuple(sorted(mapping[j][x] for x in e)) for j in ids), loops

    union = set()
    offsets = []
    for i in range((k + 2 - n) // 2 + 1):
        j = k + 2 - n - i
        # The smaller collection needs representatives only under the stabilizer of the measured pair.
        one, two = lv[i], lv[j]
        if len(one) > len(two):
            one, two = two, one
        a0 = {canonical(e, c) for e, c in one}
        print("pair", n, i, j, len(a0), len(two), flush=True)
        for a, u in sorted(a0):
            seen = set()
            for b, v in two:
                c = tuple(sorted(u + v))
                e = tuple(sorted(set(a + b)))
                seen.add((e, c))
            for e, c in seen:
                union.add(canonical(e, c))
            count += len(two)
        offsets.append([i, j, len(union)])
        print("union", n, i, len(union), round(time.monotonic() - times, 1), flush=True)
    data = dict(
        k=k,
        n=n,
        stats=catalogue0["stats"],
        assignments=count,
        offsets=offsets,
        bank=catalogue0["bank"],
        entries=sorted(union),
    )
    save_result(path, data, base)
    print("wrote", n, "unreduced", len(data["entries"]), digest(data["entries"]), flush=True)
    return data


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("n", nargs="+", type=int)
    ap.add_argument("--order", type=int, default=5)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--fresh", action="store_true")
    opt = ap.parse_args()
    for n in opt.n:
        assert 4 <= n <= opt.order + 2
        mainsets(n, opt.order, opt.out, not opt.fresh)
