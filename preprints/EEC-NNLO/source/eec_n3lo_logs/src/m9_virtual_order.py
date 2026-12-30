"""Joint pole order of the extra collinear virtual loop at slope nine, section 138."""

import argparse
from collections import Counter
from functools import lru_cache as cache
from itertools import combinations, product
from math import gcd
from pathlib import Path

from common import RESULTS, digest, read_result, save_result
from m9_virtual import (
    BASE,
    HARD,
    A,
    B,
    H,
    J,
    N,
    Q,
    S,
    chart,
    config,
    forms,
    records,
)

AB = A | B


def typ(m):
    if not m & HARD:
        return S if m == S else Q
    return (m & HARD) | (16 if m & Q else 0) | (S if m & S else 0)


def model(L, R, g0, d, kind):
    # The virtual side is the right side. Real-leg numbering follows section 121.
    vertices = []
    edges = []
    roots = []
    ends = {}

    def node(root=False):
        v = len(vertices)
        vertices.append(v)
        if root:
            roots.append(v)
        return v

    def visit(m, v, s, cycle=True):
        if m.bit_count() == 1:
            ends[s, m] = v
            return
        w = node(v is None)
        if v is not None:
            edges.append((v, w, typ(m)))
        if s and cycle and m == sum(g0):
            last = w
            for z, b in enumerate(g0):
                a = node()
                edges.append((last, a, -1 - z))
                visit(b, a, s, False)
                last = a
            edges.append((last, w, -len(g0) - 1))
            return
        group = R if s else L
        ch = [t for t in group if t != m and t & m == t]
        ch = [t for t in ch if not any(t != p and t & p == t for p in ch)]
        ch.extend(1 << i for i in range(7) if m >> i & 1 and not sum(ch) >> i & 1)
        assert len(ch) == 2
        for t in ch:
            visit(t, w, s)

    visit(127, None, 0)
    visit(127, None, 1)
    for i in range(7):
        edges.append((ends[0, 1 << i], ends[1, 1 << i], typ(1 << i)))
    assert len(edges) == 20 and len(vertices) == 14
    # Retain local incidence and the edges entering the current roots.
    by = [[] for _ in vertices]
    for i, j, v in edges:
        by[i].append(v)
        by[j].append(v)
    names = [tuple(sorted(z)) for z in by]
    order = sorted(range(14), key=lambda i: names[i])
    ids = {a: b for b, a in enumerate(order)}
    output = tuple(
        (ids[i], ids[j], m) if ids[i] < ids[j] else (ids[j], ids[i], m)
        for i, j, m in edges
    )
    return (
        tuple(sorted(output[:13]) + sorted(output[13:])),
        tuple(sorted(map(ids.get, roots))),
        tuple(map(typ, g0)),
        d,
    )


def data(base):
    counts = Counter()
    examples = {}
    for name, l, r, g, d, m in records(base):
        if m:
            if m & AB and not m & Q:
                continue
            g = (
                (m,)
                if name == "bubble"
                else tuple(1 << i for i in range(7) if m >> i & 1)
            )
            d = (1,) * (1 + len(g))
        key = config(l, r, g, d, 0)
        fam, attach, _ny, _terms, _gs, _lo, _rec = key
        if attach == "D_same" or fam == "N" and attach == "D":
            continue
        graph = model(l, r, g, d, name)
        sig = key, graph
        counts[sig] += 1
        examples.setdefault(sig, (name, l, r, g, d))
    assert sum(counts.values()) == 161406
    return counts, examples


def dot(a, b):
    return sum(i * j for i, j in zip(a, b))


def cut(rays, old, wall):
    p = [(r, dot(r, wall)) for r in rays]
    if not any(x > 0 for r, x in p):
        return ()
    if not any(x < 0 for r, x in p):
        return rays
    new = [r for r, x in p if x >= 0]
    z = {r: sum(1 << i for i, a in enumerate(old) if not dot(a, r)) for r in rays}
    for r, v in p:
        if v <= 0:
            continue
        for s, u in p:
            if u >= 0:
                continue
            m = z[r] & z[s]
            if any(m & ~z[t] == 0 for t in rays if t != r and t != s):
                continue
            q = tuple(a * v - b * u for a, b in zip(s, r))
            h = gcd(*q)
            new.append(tuple(x // h for x in q))
    return tuple(sorted(set(new)))


@cache(None)
def faces(n, support):
    axis = tuple(tuple(int(i == j) for j in range(n)) for i in range(n))
    sectors = {axis: axis}
    for p in support:
        out = {}
        for src, old in sectors.items():
            for w in p:
                new, prev = src, old
                for u in p:
                    if u == w:
                        continue
                    wall = tuple(i - j for i, j in zip(u, w))
                    new = cut(new, prev, wall)
                    if not new:
                        break
                    prev += (wall,)
                if new:
                    out[new] = prev
        sectors = out
    assert sectors
    return tuple(
        (
            rays,
            tuple(
                sum(1 << i for i, a in enumerate(old) if not dot(a, r)) for r in rays
            ),
        )
        for rays, old in sectors.items()
    )


@cache(None)
def cells(nv, ny, f, iv, iy):
    ids = [i for i in range(4 + nv + ny) if i != 4 + iv and i != 4 + nv + iy]
    hh, cc, ll = f

    def vec(p):
        vs = {tuple(m.count(k) for k in ids) for m in p}
        return tuple(
            sorted(
                v
                for v in vs
                if not any(t != v and all(q <= z for q, z in zip(t, v)) for t in vs)
            )
        )

    ps = {vec(p) for p in (*BASE, hh, cc, *ll) if p}
    lookup = {
        tuple(w[k] for k in ids): (w, h, c, l)
        for w, h, c, l in chart(nv, ny, f, iv, iy)
    }
    ss = faces(len(ids), tuple(sorted(p for p in ps if len(p) > 1)))
    assert set(lookup) == {r for rays, _ in ss for r in rays}
    return tuple((tuple(lookup[z] for z in rays), zeros) for rays, zeros in ss)


@cache(None)
def bound(zeros, reg, weights):
    active = [i for i, v in enumerate(reg) if not v]
    safe = [i for i, v in enumerate(reg) if v]

    def rank(ix):
        bas = {}
        for i in ix:
            v = weights[i]
            for j in sorted(bas):
                if v[j]:
                    b = bas[j]
                    v = tuple(x * b[j] - v[j] * y for x, y in zip(v, b))
            if any(v):
                bas[next(i for i, x in enumerate(v) if x)] = v
        return len(bas)

    top = rank(active)
    if not safe:
        return top
    for k in range(top, 0, -1):
        for g in combinations(active, k):
            common = -1
            for i in g:
                common &= zeros[i]
            if not any(common & ~zeros[i] == 0 for i in safe) and rank(g) == k:
                return k
    return 0


@cache(None)
def new_charts(key):
    fam, _attach, ny, terms, gs, _lo, rec = key
    # For N: Z=Y E/(JX) near 0 or infinity. For R: no additional variable.
    out = []
    for end, flip, iy in product((A, B), ((1, -1) if fam == "N" else (0,)), range(ny)):
        # Axes X,J,T,u, (Z), projective y ratios
        ys = 4 + int(bool(flip))
        n = ys + ny - 1
        eye = tuple(tuple(int(i == k) for i in range(n)) for k in range(n))
        x, j, _d, _u = eye[:4]

        def vec(*args):
            return tuple(map(sum, zip(*args)))

        zero = (0,) * n
        y = eye[ys : ys + iy] + (zero,) + eye[ys + iy :]
        z = tuple(flip * v for v in eye[4]) if flip else zero
        ll = forms(key, end)[2]
        mf = eye[:4] + (zero,) * (1 + len(gs)) + y

        def poly(t):
            return tuple(
                sorted(
                    v
                    for v in t
                    if not any(p != v and all(a <= b for a, b in zip(p, v)) for p in t)
                )
            )

        support = set()
        for L in (*BASE, *ll):
            support.add(poly({vec(*(mf[k] for k in r)) for r in L}))
        F = set()
        for ij, h, c in terms:
            a = vec(*(y[i] for i in ij))
            if fam == "R":
                F.add(a)
            else:
                if h:
                    F.add(vec(a, x))
                    F.add(vec(a, j))
                if c & H:
                    F.add(vec(a, z, x))
                if c & J:
                    F.add(vec(a, z, j))
        support.add(poly(F))
        supp = tuple(sorted(p for p in support if len(p) > 1))
        for rays, zeros in faces(n, supp):
            rows = []
            for r in rays:
                X, Jj, T, U = r[:4]
                Z = dot(z, r)
                f = min(dot(q, r) for q in F)
                y0 = tuple(dot(yi, r) for yi in y)
                vs = r[:4] + (0,) * (1 + len(gs)) + y0
                ls = tuple(min(sum(vs[k] for k in mon) for mon in L) for L in ll)
                eff = f - min(X, Jj) if fam == "N" else f
                s = max(X, Jj) + Z
                a = (X + Jj if fam == "N" else s + T) + eff
                coeff = (
                    2 * (X + Jj) + 5 * T - 3 * U + 6 * s + a
                    if fam == "N"
                    else 2 * (X + Jj)
                    + 6 * T
                    - (3 if end == rec else 4) * U
                    + 7 * s
                    + eff
                )
                regular = not any((X, Jj, T, U, Z, eff, *ls))
                assert coeff or regular, (key, r, s, a, eff, coeff)
                rows.append((vs, eff, Z, ls))
            out.append((tuple(rows), zeros))
    return tuple(out)


@cache(None)
def estimate(groups, d, attach, x, j, t, a, widths):
    s = max(x, j)

    def cost(mask):
        hw = mask & HARD
        if not hw:
            return 2 * s + t
        if hw == N:
            return x + j
        if hw in (H, J):
            return s + (x if hw == H else j)
        if hw in (A, B):
            return s + t
        return min(v for p, v in ((H, x), (J, j), (AB, t)) if hw & p == p)

    def interval(i, l):
        g = 0
        for m in groups[min(i, l) : max(i, l)]:
            g |= m
        return g

    assert {x, j, t} <= {0, 1}
    assert min(widths) >= 0 and max(widths) <= a
    assert all(
        widths[i] + widths[l] <= a + cost(interval(i, l))
        for i, l in combinations(range(len(d)), 2)
    )
    scalar = 3 * x + j + t + 2 * s + 2 * t - sum(widths) + 2 * a
    if attach == "D":
        scalar += 2 * s + t
    base = [cost(m) if m not in (66, Q) else 0 for m in range(128)] + [0] * len(d)
    qs = []
    for I, rho in product((AB,) if t else (A, B), range(min(a, 1) + 1)):

        def grade_pair(m, I=I):
            if m == S:
                return (2 * (s + t), 2 * (s + t) - 1)
            if not m & HARD:
                return (2 * s, 2 * (s + t) - 1)
            return tuple(
                min(
                    val
                    for f, val in (
                        (H, 2 * x - o),
                        (J, 2 * j - o),
                        (A, o if I & A else -o),
                        (B, o if I & B else -o),
                    )
                    if m & f
                )
                for o in (0, 1)
            )

        edges = [grade_pair(m) for m in range(128)] + [None] * len(d)
        for z in range(len(d)):
            g = [a - rho, a - 1 + rho]
            for h0, w0 in enumerate(widths):
                if z == h0:
                    continue
                q = grade_pair(interval(z, h0))
                for t0 in (0, 1):
                    g[t0] = min(g[t0], q[t0] + 2 * (a - w0))
            edges[-1 - z] = tuple(g)
        qs.append(tuple(zip(*edges)))
    return scalar, base, qs


@cache(None)
def stars(graph):
    edges, roots, _groups, _d = graph
    by = [[] for _ in range(14)]
    for i, l, m in edges:
        by[i].append(m)
        by[l].append(m)
    costs = tuple(m for i, l, m in edges[:13])
    off = tuple(i for i in range(14) if i not in roots)
    I = {u: i for i, u in enumerate(off)}
    cross = tuple((I[i], I[l]) for i, l, m in edges if i in I and l in I)
    return costs, tuple(tuple(by[i]) for i in off), cross


def good(graph, key, row):
    _edges, _roots, groups, d = graph
    fam, attach, _ny, _terms, gs, _lo, _rec = key
    w, h, c, ls = row
    x, j, t, u, _v0 = w[:5]
    if c or u:
        return "other"
    s = max(x, j)
    a = x + j + h if fam == "N" else s + t + h
    low = iter(ls)
    yy = iter(w[5 + len(gs) :])
    widths = tuple(a - next(yy) if z else next(low) for z in d)
    scalar, base, cases = estimate(groups, d, attach, x, j, t, a, widths)
    costs, by, cross = stars(graph)
    ct = scalar - sum(base[i] for i in costs)
    best = -100
    for r0, r1 in cases:
        g0 = [min(r0[i], r0[l], r0[m]) for i, l, m in by]
        q = 2 * ct + sum(g0)
        if q > 0:
            return "ok"
        pick = [min(r1[i], r1[l], r1[m]) > val for val, (i, l, m) in zip(g0, by)]
        score = q + max(0, sum(pick) - sum(pick[i] != pick[l] for i, l in cross))
        if score > 0:
            return "ok"
        best = max(best, score)
    return "eq" + str(best)


@cache(None)
def alternate_graph(key):
    fam, _typ, ny, _terms, gs, lo, _rec = key
    assert fam == "N" and not gs and len(lo) == 2 and ny in (3, 4)
    cases = []
    for end, iy in product((A, B), range(ny)):
        f = forms(key, end)
        for rays, zeros in cells(1, ny, f, 0, iy):
            regs = tuple(not any((*w[:4], *ls)) and h >= c for w, h, c, ls in rays)
            weights = tuple(r[0] for r in rays)
            cases.append((rays, zeros, regs, weights))
    return cases


def alternate(k, g):
    memo = {}
    top = 0
    for rays, zeros, regs, weights in alternate_graph(k):
        safe = list(regs)
        for i, row in enumerate(rays):
            w, h, c, ls = row
            if not any(w[:3]):
                continue
            if row not in memo:
                if c - h != min(w[0], w[1]):
                    memo[row] = False
                else:
                    memo[row] = good(g, k, (w, h, 0, ls)) == "ok"
            if memo[row]:
                safe[i] = True
        top = max(top, 1 + bound(zeros, tuple(safe), weights))
    return top


@cache(None)
def basecases(key):
    fam, _typ, ny, _terms, _gs, lo, _rec = key
    # A bubble on a single shifted leg has equal incoming and outgoing bridges.
    reserve_z = fam == "N" and ny == 2 and not lo and not _terms[0][1]
    clauses = set()
    for rays, zeros in new_charts(key):
        for mode in (0, 1):
            if fam == "R" and mode and ny == 3 and len(lo):
                continue
            safe = []
            for w, h, z, ls in rays:
                notphys = not any(w[:4])
                if fam == "N":
                    safe.append(
                        notphys
                        and (z == 0 if reserve_z else z >= 0)
                        and not any(ls)
                        and (mode or h == 0)
                    )
                else:
                    safe.append(notphys and not any(ls) and (mode or h == 0))
            weights = tuple(r[0] + (r[2],) for r in rays)
            limit = (5 if fam == "N" else 3) - mode
            if bound(zeros, tuple(safe), weights) <= limit:
                continue
            # A sufficient hitting condition for every independent collection to be short.
            good = [i for i, v in enumerate(safe) if v]
            bad = [i for i, v in enumerate(safe) if not v]
            for g in combinations(bad, limit + 1):
                common = -1
                for i in g:
                    common &= zeros[i]
                if any(common & ~zeros[i] == 0 for i in good):
                    continue
                if bound(
                    (0,) * len(g), (False,) * len(g), tuple(weights[i] for i in g)
                ) != len(g):
                    continue
                hard = tuple(sorted(rays[i] for i in g if any(rays[i][0][:3])))
                if not hard:
                    raise AssertionError((key, mode, g))
                clauses.add((mode, hard))
    return tuple(sorted(clauses, key=lambda k: len(k[1])))


@cache(None)
def clauses(key):
    result = []
    for m, entries in basecases(key):
        collection = frozenset(entries)
        if not any(h <= collection for h in result):
            result.append(collection)
    return tuple(result)


def count(c):
    return [[*k, v] for k, v in sorted(c.items())]


def compute(base=RESULTS):
    cs, ex = data(base)
    source = Counter()
    results = Counter()
    examples = {}
    sizes = Counter()
    points = Counter()
    for (key, graph), mult in cs.items():
        fam, attach, ny, terms, _gs, lo, rec = key
        assert len(terms) == 1 and terms[0][0] == (0, ny - 1) if fam == "R" else True
        if fam == "R":
            assert (ny, len(lo)) in (
                (2, 0),
                (2, 1),
                (2, 2),
                (2, 3),
                (3, 0),
                (3, 1),
                (3, 2),
                (3, 3),
            )
            g = sum(
                1 for _, _, m in graph[0][:13] if m > 0 and m & HARD == rec and m & Q
            )
            assert g == (4 - ny if not lo else 3 - ny)
        else:
            assert sum(
                1 for _, _, m in graph[0][:13] if m > 0 and m & HARD in (H, J) and m & Q
            ) <= (2 if ny == 2 and not lo and not terms[0][1] else 1)
        source[fam, attach, ny, len(lo)] += mult
        memo = {}
        why = "regular"
        for collection in clauses(key):
            for row in sorted(collection, reverse=True):
                if row not in memo:
                    memo[row] = good(graph, key, row)
                    points[fam, memo[row]] += 1
                if memo[row] == "ok":
                    break
            else:
                assert len(collection) == 1
                (v,) = collection
                w, h, z, ls = v
                assert memo[v] == "eq0" and not any(w[3:]) and not h and not z
                _name, _L, _R, _G, d = ex[key, graph]
                if fam == "N":
                    assert w[:3] == (0, 0, 1) and not any(ls)
                    # Check the no-Gamma case separately before changing charts.
                    assert all(
                        any(good(graph, key, row) == "ok" for row in c)
                        for m, c in basecases(key)
                        if m == 0
                    )
                    assert alternate(key, graph) <= 5
                    why = "second_chart"
                else:
                    assert w[:3] == (0, 1, 0) and all(t == 1 for t in ls)
                    assert all(
                        good(graph, key, row) == "ok"
                        for row in {a for rs, _ in new_charts(key) for a in rs}
                        if row != v and any(row[0][:3])
                    )
                    # The unboosted grade is exactly zero on the J-axis.
                    scalar, basecost, frames = estimate(
                        graph[2], d, attach, 0, 1, 0, 1, (1,) * len(d)
                    )
                    costs, by, _ = stars(graph)
                    grade = frames[0][0]
                    assert (
                        2 * (scalar - sum(basecost[i] for i in costs))
                        + sum(min(grade[i] for i in star) for star in by)
                        == 0
                    )
                    # The ordered groups at the only marginal J-axis.
                    kind = tuple(
                        "Q" if not m & HARD else "J" if m & HARD == J else "R"
                        for m in graph[2]
                    )
                    assert (kind, d) in (
                        (("R", "Q"), (1, 1, 1)),
                        (("R", "J"), (1, 1, 0)),
                        (("Q", "R", "J"), (1, 1, 1, 0)),
                        (("R", "Q", "J"), (1, 1, 1, 0)),
                    )
                    assert all(not (m & Q) for m in graph[2] if m & HARD == J)
                    assert all(
                        m & HARD == rec if z == "R" else (m & Q) if z == "Q" else True
                        for m, z in zip(graph[2], kind)
                    )
                    assert (
                        lo
                        == {
                            "RQ": (),
                            "RJ": (((0, rec | J),),),
                            "RQJ": (((0, rec | J),),),
                            "QRJ": (((0, rec | J), (1, rec | J)),),
                        }["".join(kind)]
                    )
                    why = "".join(kind)
                examples.setdefault(fam + "_" + why, ex[key, graph])
        results[fam, why] += mult
    for key in sorted({k for k, g in cs}):
        sizes[key[0], "supports"] += 1
        sizes[key[0], "regions"] += len(new_charts(key))
        sizes[key[0], "tests"] += len(basecases(key))
        sizes[key[0], "minimal"] += len(clauses(key))
    assert results["N", "second_chart"] == 312
    assert (
        sum(n for (f, m), n in results.items() if f == "R" and m != "regular") == 4608
    )
    return {
        "source": count(source),
        "cases": count(results),
        "sizes": count(sizes),
        "tested": count(points),
        "examples": examples,
        "compressed": len(cs),
        "total": sum(cs.values()),
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source", type=Path, default=RESULTS)
    p.add_argument("--out", type=Path, default=RESULTS)
    p.add_argument("--check", action="store_true")
    a = p.parse_args()
    result = compute(a.source)
    name = "m9_virtual_order.json"
    if a.check:
        assert digest(result) == digest(read_result(name, a.out))
    else:
        save_result(name, result, a.out)
    print(result["sizes"], result["cases"], digest(result))


if __name__ == "__main__":
    main()

