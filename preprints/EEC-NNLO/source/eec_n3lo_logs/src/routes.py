"""Identify the fifth slope from physical, labelled cuts and in the reverse direction.

No graph is accepted solely by matching a spanning polynomial. Regenerate
the labelled graph on both sides, and attach rho and propagator orders to
the individual masks and loop edges before comparing the exceptional list.
"""

import math, time
from functools import lru_cache
from collections import Counter, defaultdict
from itertools import product, combinations
import numpy as np
from common import from_log, save_result, digest, RESULTS
from graphs import (
    bits,
    treeall,
    mapper,
    relabel,
    sep,
    shape,
    combine,
    simple,
    normalize,
    canonicalkey,
    extend,
    graphN,
    canon_loop,
    twosides,
)
from fan import fmpz_mat, rawweights

t0 = time.perf_counter()


@lru_cache(None)
def ymaps(n):
    return [M for M in mapper(n) if M[3] == 3]


def idxkey(n, raw):
    return min(relabel(raw, M) for M in ymaps(n))


def hardtree(g, shift):
    return (
        [tuple(j + shift if j >= 0 else j for j in e) for e in g if min(e) >= 0],
        g[4][1] + shift,
        [z[1] + shift for z in g[:4][::-1]],
    )


def yskeleton():
    """Enumerate the 945 cuts. 0..2 and 3..5 are hard, 6=UN,7=U5,8=U6,9=W."""
    G = treeall(4)
    for gl in sorted(G):
        il, rl, l = hardtree(gl, 0)
        if l[0] != l[1]:
            continue
        for gr in sorted(G):
            ir, rr, r = hardtree(gr, 3)
            for pos in (0, 1, 2):
                a = il.copy()
                e = l.copy()
                if pos == 2:
                    link = next(v for v in a if l[0] in v)
                    a.remove(link)
                    a.extend([(link[0], 6), (link[1], 6)])
                else:
                    a.append((e[pos], 6))
                    e[pos] = 6
                hard = (
                    a
                    + ir.copy()
                    + [(e[i], r[i]) for i in range(2)]
                    + [(e[2], 7), (7, r[2]), (e[3], 8), (8, r[3])]
                )
                soft = [(6, 9), (7, 9), (8, 9)]
                for h5, h6, w in product((0, 1), repeat=3):
                    if (h5, h6, w) == (0, 0, 1):
                        continue
                    color = [0, 0, 0, 1, 1, 1, 0, h5, h6, w]
                    L = []
                    R = []
                    legs = []
                    for i, (x, y) in enumerate(hard + soft):
                        if color[x] != color[y]:
                            legs.append((x, y) if color[x] == 0 else (y, x))
                        elif color[x] == 0:
                            L.append((x, y))
                        else:
                            R.append((x, y))
                    n = len(legs)
                    assert n in (4, 5, 6)
                    assert set(sum((list(lg) for lg in legs[:2]), [])).issubset({0, 1, 2, 3, 4, 5, 6})
                    hl = (
                        rl,
                        sum(1 << i for i, c in enumerate(color) if not c),
                        tuple(L),
                        tuple(i for i, j in legs),
                    )
                    hr = (
                        rr,
                        sum(1 << i for i, c in enumerate(color) if c),
                        tuple(R),
                        tuple(j for i, j in legs),
                    )
                    q = shape(hl)
                    t = shape(hr)
                    if q is None or t is None:
                        raise ValueError(hl, hr)
                    x = combine(simple(n, *q), simple(n, *t))
                    yield n, idxkey(n, x), (h5, h6, w), pos, hl, hr, l[0]


def perm12(n):
    return [tuple(h.bit_length() - 1 for h in [M[1 << i] for i in range(n)]) for M in ymaps(n)]


@lru_cache(None)
def relabG(g, m):
    return normalize([(-m[-a - 2] - 2 if a < -1 else a, b) for a, b in g])


def asgraph(hl):
    root, vs, es, ms = hl
    B = list(bits(vs))
    d = {v: i for i, v in enumerate(B)}
    return normalize(
        [(d[a], d[b]) for a, b in es] + [(-1, d[root])] + [(-i - 2, d[u]) for i, u in enumerate(ms)]
    )


def point(n, pair, pos, h1, h2, center):
    loops = []
    a = shape(h1, loops)
    b = shape(h2, loops)
    e = tuple(sorted(set(a[0] + b[0])))
    L = a[1] + b[1]
    assert len(L) == len(loops) and len(L) == (n < 6)
    s = lambda M: 2 if not (M & 15) else (1 if (M & 15) in (1, 2, 3, 4, 8) else 0)

    def scale(edge):
        if 9 in edge:
            return 2
        if any(i in edge for i in [6, 7, 8, center]):
            return 1
        return 0

    for sides in [h1, h2]:
        for i, edge in enumerate(sides[2]):
            loc = sep(sides, {i})
            if loc:
                exp = s(loc[0])
                if 9 in edge:
                    assert exp == 2
                if 9 not in edge and (7 in edge or 8 in edge):
                    assert exp == 1
    q = (e, (), L)
    rho = [0, 0] + [1] * (n - 4)
    va = [-s(M) for M in e]
    sc = math.lcm(1, *[l + 1 for N, l, u, f in L])
    a0 = rho[-1]
    val = [(v - a0) * sc for v in rho[:-1]] + [(v + a0) * sc for v in va]
    for edges, (N, l, u, f) in zip(loops, L):
        v = [-scale(edge) + a0 for edge in edges]
        h = min(sum(v[j] for j in term) for term in u)
        val.extend(x * sc - h * sc // (l + 1) for x in v)
    return q, tuple(val), sc


@lru_cache(None)
def proof(n, q, values, sc):
    e, p, L = q
    A, _, G = rawweights(n, q)
    assert len(G) == n - 2
    r = np.array(values, dtype=np.int64)
    B = [(x @ r).min() for x in A]
    assert B[1] + B[2] + B[3] - B[4] - B[0] == sc, (n, values, B)
    Y = []
    for x, h in zip(A, B):
        y = x[x @ r == h]
        Y.extend((y[1:] - y[0]).tolist())
    assert fmpz_mat(Y).rank() == len(r) - 1
    S = (
        sc
        + sum(r[: n - 3])
        - 4 * B[0]
        + B[1]
        - 2 * (B[1] + B[2] + B[3])
        - sum((l + 1) * B[5 + j] for j, (N, l, u, f) in enumerate(L))
    )
    assert S == 5 * sc, (n, values, B, S)
    return S


def unpack_point(n, key, r, w):
    """Convert a t-ray (without x) to normalized spectator and propagator orders."""
    e, p, L = key
    assert not p
    c = list(r[: n - 3]) + [0]
    base = min(c)
    rho = tuple((v - base) // w for v in c)
    assert all((v - base) % w == 0 for v in c)
    off = n - 3
    edge = list(r[off : off + len(e)])
    off += len(e)
    for size, ell, u, f in L:
        block = r[off : off + size]
        off += size
        val = min(sum(block[j] for j in term) for term in u)
        edge.extend(v + val for v in block)
    assert len(r) == off and all((v + base) % w == 0 for v in edge)
    return rho, tuple(-(v + base) // w for v in edge)


def check_anchors(n, key, r, w):
    """Normalized leading blocks in 05_matching. A soft block must be grounded."""
    e, p, L = key
    rho, delta = unpack_point(n, key, r, w)
    assert sorted(rho) == [0, 0] + [1] * (n - 4)
    assert delta.count(2) + (n - 4) == 3
    coeff = list(zip(e, delta))
    step = n - 3 + len(e)
    base = min(list(r[: n - 3]) + [0])
    for size, ell, u, f in L:
        block = r[step : step + size]
        step += size
        for term, mask in f:
            value = sum(block[j] for j in term) + base
            assert value % w == 0
            coeff.append((mask, -value // w))
    grounded = {i for i, t in enumerate(rho, 2) if not t}
    edges = []
    for i, j in combinations(range(n), 2):
        mm = (1 << i) | (1 << j)
        growth = max([d for mask, d in coeff if mask & mm == mm] + [0])
        if i < 2:
            assert growth <= (1 if j < 2 else rho[j - 2])
        else:
            cap = rho[i - 2] + rho[j - 2]
            assert growth <= cap
            if growth == cap:
                edges.append((i, j))
    for _ in range(n):
        for i, j in edges:
            if i in grounded or j in grounded:
                grounded.update([i, j])
    assert grounded == set(range(2, n))


@lru_cache(None)
def signature(n, key, rho, delta, M):
    """Canonical signed loop labels. Negative singleton tags cannot mimic two-forests."""
    e, p, L = key
    assert not p and M[3] == 3
    proj = tuple(sorted((M[1 << (j + 2)], x) for j, x in enumerate(rho)))
    bridges = tuple(sorted((M[a], d) for a, d in zip(e, delta)))
    offset = len(e)
    loops = []
    for ne, l, u, f in L:
        data = [(term, M[mask]) for term, mask in f]
        data.extend(((j,), -1 - int(delta[offset + j])) for j in range(ne))
        loops.append(canon_loop((ne, l, u, tuple(sorted(data)))))
        offset += ne
    assert offset == len(delta)
    return proj, bridges, tuple(sorted(loops))


def models():
    allmarks = defaultdict(lambda: defaultdict(lambda: defaultdict(set)))
    shapes = defaultdict(set)
    stats = Counter()
    witnesses = []
    for n, canonical, flags, pos, left, right, center in yskeleton():
        p, r, w = point(n, flags, pos, left, right, center)
        proof(n, p, r, w)
        check_anchors(n, p, r, w)
        a, b = asgraph(left), asgraph(right)
        assert idxkey(n, combine(graphN(a, n), graphN(b, n))) == canonical
        rho, delta = unpack_point(n, p, r, w)
        shapes[n].add(canonical)
        stats[n] += 1
        witnesses.append(
            dict(
                n=n,
                flags=flags,
                branch=pos,
                left=left,
                right=right,
                order=r,
                weight=w,
                key=p,
                center=center,
                rho=rho,
                delta=delta,
            )
        )
        for m in perm12(n):
            x = relabG(a, m)
            y = relabG(b, m)
            marker = (flags[2], tuple(sorted(m[4:])))
            value = (p, rho, delta, m)
            allmarks[n][x, y][marker].add(value)
            allmarks[n][y, x][marker].add(value)
    assert stats == Counter({4: 135, 5: 405, 6: 405})
    return allmarks, shapes, witnesses


def original_flags(n, sy):
    """Per-family exceptions and branch multiplicities from two separate enumerations."""
    err, bad, miss, extra = from_log(f"all{n}vc", f"RES{n}0")
    ee, model, mm, extras = from_log("yresults", f"RES{n}0")
    link = from_log("yresults", f"X{n}0")
    multi = from_log("ymatched", f"X{n}1")
    assert not (err or miss or ee or mm)
    assert len(set(link)) == len(link) == len(multi) == len(model) == len(bad) == len(sy)
    actual = {(g, i): v for g, i, v in bad}
    assert {(g, i): v for g, i, v in extra} == actual
    assert {link[i]: v for _, i, v in model} == actual
    assert all(count == [len(actual[k])] for k, count in zip(link, multi))
    table = twosides(n)
    out = {}
    for key, (g, i) in zip(sorted(sy), link):
        assert table[g][i] == key
        rays = []
        for index, w, s, V in actual[g, i]:
            assert s == 5 * w and all(t % w == 0 for t in V)
            v = [t // w for t in V]
            assert v[n - 3] == 1
            c = v[: n - 3] + [0]
            a = min(c)
            rho = tuple(z - a for z in c)
            delta = tuple(-z - a for z in v[n - 2 :])
            rays.append((rho, delta))
        out[key] = (g, i, rays)
    return out


def auditY(n, models_n, sy):
    ref = original_flags(n, sy)
    ms = perm12(n)
    g = treeall(n)
    sides = []
    for loops in range(7 - n):
        if loops:
            g = extend(n - 1 + 2 * (loops - 1), g)
        X = {}
        for z in g:
            h = graphN(z, n)
            if h is not None:
                X[z] = canonicalkey(h)
        sides.append(X)
    target = {relabel(key, M): key for key in sy for M in ymaps(n)}
    ident = tuple(range(1 << n))
    counts = Counter()
    matched = []
    total = 0
    for l in range((6 - n) // 2 + 1):
        S = set(sides[l])
        left = []
        while S:
            h = min(S)
            S -= {relabG(h, m) for m in ms}
            left.append(h)
        for g1 in left:
            X = sides[l][g1]
            for g2, Y in sorted(sides[-1 - l].items()):
                total += 1
                K = combine(X, Y)
                key = target.get(K)
                marks = models_n.get((g1, g2))
                assert bool(marks) == bool(key)
                if not marks:
                    continue
                side, index, ref_rays = ref[key]
                M = next(x for x in ymaps(n) if relabel(K, x) == key)
                wanted = Counter(signature(n, key, r, d, ident) for r, d in ref_rays)
                got = Counter()
                for mark, records in sorted(marks.items()):
                    values = set()
                    for q, r, d, m in records:
                        mask_map = tuple(M[sum(1 << m[i] for i in bits(h))] for h in range(1 << n))
                        assert relabel(q, mask_map) == key
                        values.add(signature(n, q, r, d, mask_map))
                    assert len(values) == 1, (n, index, mark, len(values))
                    got.update(values)
                assert got == wanted, (n, index, marks, wanted, got)
                counts[key] += 1
                matched.append(
                    dict(id=[side, index], side1=g1, side2=g2, marks=sorted(marks), orders=ref_rays)
                )
    assert set(counts) == sy
    assert (total, len(matched)) == {4: (14730, 54), 5: (20925, 210), 6: (38745, 642)}[n]
    return dict(
        particles=n,
        raw=total,
        matched=len(matched),
        supports=len(sy),
        rays=sum(len(v[2]) for v in ref.values()),
        doubles=sum(len(v[2]) == 2 for v in ref.values()),
    ), matched


def audit(base=RESULTS):
    data, keys, witnesses = models()
    summary = []
    matched = []
    for n in (4, 5, 6):
        s, m = auditY(n, data[n], keys[n])
        print(s, round(time.perf_counter() - t0, 1), flush=True)
        summary.append(s)
        matched.extend(m)
    assert sum(s["rays"] for s in summary) == 267
    assert sum(s["supports"] for s in summary) == 254
    obj = dict(cuts=witnesses, matched=matched)
    report = dict(
        summary=summary, cuts=len(witnesses), raw_matches=len(matched), record_digest=digest(obj)
    )
    save_result("routes.json.gz", obj, base)
    save_result("routes_summary.json", report, base)
    return report


if __name__ == "__main__":
    import argparse
    from pathlib import Path

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    args = parser.parse_args()
    audit(args.out)
