"""Finite residual graphs for the next-to-highest NS and leading singlet flavour powers.

The count of uncut two-point quark bubbles is unrestricted. Tests use all
propagator shifts independently, a superset of the physical gluon chains.
"""

import time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed
from collections import Counter, defaultdict
from itertools import combinations, product, permutations
from common import save_result, read_result, freeze, RESULTS, digest
from graphs import shape, simple, pairshapes, canonicalkey
from fan import certify


def match(stubs):
    if not stubs:
        yield ()
        return
    h = stubs[0]
    last = -1
    for i, t in enumerate(stubs[1:], 1):
        if t == h or t == last:
            continue
        last = t
        for tail in match(stubs[1:i] + stubs[i + 1 :]):
            yield ((h, t),) + tail


def necklaces(k, nf):
    for f in product(range(2, 2 * k - 2 * nf + 1), repeat=nf + 1):
        if 2 in f[1:] or sum(f) > 2 * k or tuple(sorted(f[1:])) != f[1:]:
            continue
        for g4 in range((2 * k - sum(f)) // 2 + 1):
            g3 = 2 * k - sum(f) - 2 * g4
            stubs = list(range(2, 2 + sum(f)))
            v = 2 + sum(f)
            for s in [3] * g3 + [4] * g4:
                stubs.extend([v] * s)
                v += 1
            for pos in range(f[0] // 2 + 1):
                qq = []
                j = 2
                for i, d in enumerate(f):
                    u = list(range(j, j + d))
                    j += d
                    if not i:
                        u = [0] + u[:pos] + [1] + u[pos:]
                    qq.extend(zip(u, u[1:] + u[:1]))
                seen = set()
                for gl in match(stubs):
                    gl = tuple(sorted(gl))
                    if gl in seen:
                        continue
                    seen.add(gl)
                    yield v, tuple(qq) + gl, len(qq)


def singlet_cycles(k, nf):
    assert k == 3 and nf == 0
    for a, b, c in permutations((5, 6, 7)):
        yield (
            8,
            ((0, 2), (2, 3), (3, 4), (4, 0), (1, 5), (5, 6), (6, 7), (7, 1), (2, a), (3, b), (4, c)),
            8,
        )


def reach(adj, mask, root):
    seen = 1 << root
    todo = seen
    while todo:
        k = todo & -todo
        todo -= k
        new = adj[k.bit_length() - 1] & mask & ~seen
        seen |= new
        todo |= new
    return seen


def cuts(k, nf, sg):
    for v, E, nq in (singlet_cycles if sg else necklaces)(k, nf):
        adj = [0] * v
        allv = (1 << v) - 1
        for a, b in E:
            adj[a] |= 1 << b
            adj[b] |= 1 << a
        if reach(adj, allv, 0) != allv:
            continue
        for m in range(1, allv, 4):
            o = allv ^ m
            if reach(adj, m, 0) != m or reach(adj, o, 1) != o:
                continue
            L = []
            R = []
            cross = []
            G = []
            for ix, (i, j) in enumerate(E):
                a = (m >> i) & 1
                b = (m >> j) & 1
                if a != b:
                    if ix >= nq:
                        G.append(len(cross))
                    cross.append((i, j) if a else (j, i))
                elif a:
                    L.append((i, j))
                else:
                    R.append((i, j))
            n = len(cross)
            assert n <= k + 2
            for h in range(len(G) + 1):
                for subset in combinations(G, h):
                    if n + h < 3:
                        continue
                    m1 = m
                    o1 = o
                    L1 = L.copy()
                    R1 = R.copy()
                    legs = cross.copy()
                    for number, idx in enumerate(subset):
                        u = 2 * number + v
                        w = u + 1
                        x, y = legs[idx]
                        m1 |= 1 << u
                        o1 |= 1 << w
                        L1.append((x, u))
                        R1.append((y, w))
                        legs[idx] = (u, w)
                        legs.append((u, w))
                    yield (
                        h,
                        (0, m1, tuple(L1), tuple(i for i, j in legs)),
                        (1, o1, tuple(R1), tuple(j for i, j in legs)),
                    )


def catalog(sg=False):
    out = defaultdict(set)
    for r in [0] if sg else range(3):
        base = r + (3 if sg else 2)
        for h, x, y in cuts(base, r, sg):
            a, b = shape(x), shape(y)
            n = len(x[-1])
            k = base + h
            if a is None or b is None:
                continue
            e = tuple(sorted(set(a[0] + b[0])))
            loops = tuple(sorted(a[1] + b[1]))
            assert sum(t[1] for t in loops) == k + 2 - n
            assert k <= 6 and n <= 6
            out[k, n].add(canonicalkey(simple(n, e, loops)))
    T = {kn: pairshapes(kn[1], items) for kn, items in sorted(out.items())}
    assert sum(map(len, T.values())) == (358 if sg else 700)
    return T


def name(sg):
    return "singlet" if sg else "non_singlet"


def summarize(sg, rows):
    counts = Counter()
    deg = Counter()
    arcs = Counter()
    for row in rows:
        k, n, i = row["id"]
        ray = row["rays"]
        assert i == counts[k, n]
        counts[k, n] += 1
        for r in ray:
            assert all(d in (0, 1) for d in r["delta"]) and 1 <= r["slope"] <= k
            deg[r["slope"]] += 1
        for a, b, face, w in row["conflicts"]:
            low, high = sorted([ray[a]["slope"], ray[b]["slope"]])
            assert a in face and b in face and w in face and ray[w]["slope"] < low
            arcs[low, high] += 1
    assert len(rows) == (358 if sg else 700)
    assert [deg[d] for d in range(1, 7)] == (
        [358, 242, 400, 301, 55, 0] if sg else [687, 301, 367, 309, 70, 8]
    )
    assert sum(arcs.values()) == (264 if sg else 84)
    return dict(
        sector=name(sg),
        families=len(rows),
        rays=sum(deg.values()),
        slopes=dict(deg),
        groups={f"{k},{n}": v for (k, n), v in sorted(counts.items())},
        pairs={f"{a},{b}": v for (a, b), v in sorted(arcs.items())},
        record_digest=digest(rows),
    )


def verify(sg, base=RESULTS, check_ranks=False):
    rows = read_result(name(sg) + ".json.gz", base)
    summary = summarize(sg, rows)
    assert digest(summary) == digest(read_result(name(sg) + "_summary.json", base))
    if check_ranks:
        T = catalog(sg)
        for r in rows:
            k, n, i = r["id"]
            key = freeze(r["key"])
            assert T[k, n][i] == key
            s = certify(key, n, k, True, stored=r["rays"])
            assert r["rays"] == s["rays"] and r["conflicts"] == s["conflicts"]
    return summary


def generate(sg, base=RESULTS, jobs=3, resume=False):
    t = time.perf_counter()
    T = catalog(sg)
    location = base / "shards" / name(sg)

    def single(args):
        k, n, i, key = args
        return dict(id=[k, n, i], key=key, **certify(key, n, k, True))

    data = []
    errors = []
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        for (k, n), keys in T.items():
            tag = f"core_{k}_{n}.json.gz"
            if resume and (location / tag).is_file():
                res = read_result(tag, location)
                assert [freeze(r["key"]) for r in res] == keys
            else:
                res = []
                if resume and (location / ("incomplete_" + tag)).is_file():
                    res = read_result("incomplete_" + tag, location)
                    for row in res:
                        a, b, i = row["id"]
                        assert (a, b) == (k, n) and keys[i] == freeze(row["key"])
                        check = certify(keys[i], n, k, True, stored=row["rays"])
                        assert check["rays"] == row["rays"] and check["conflicts"] == row["conflicts"]
                complete = {row["id"][-1] for row in res}
                assert len(complete) == len(res)
                todo = {
                    pool.submit(single, (k, n, i, key)): i
                    for i, key in enumerate(keys)
                    if i not in complete
                }
                for f in as_completed(todo):
                    try:
                        res.append(f.result())
                    except Exception as er:
                        errors.append((k, n, todo[f], repr(er)))
                        print("failure", errors[-1], flush=True)
                res.sort(key=lambda r: r["id"])
                if len(res) == len(keys):
                    save_result(tag, res, location)
                else:
                    save_result("incomplete_" + tag, res, location)
            print(name(sg), k, n, len(res), len(keys), round(time.perf_counter() - t, 2), flush=True)
            data.extend(res)
    if errors:
        raise RuntimeError(errors)
    report = summarize(sg, data)
    save_result(name(sg) + ".json.gz", data, base)
    save_result(name(sg) + "_summary.json", report, base)
    print(report, flush=True)


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sector", choices=["sg", "ns"])
    parser.add_argument("--out", type=Path, default=RESULTS)
    parser.add_argument("--resume", action="store_true")
    parser.add_argument("--jobs", type=int, default=3)
    args = parser.parse_args()
    generate(args.sector == "sg", args.out, args.jobs, args.resume)
