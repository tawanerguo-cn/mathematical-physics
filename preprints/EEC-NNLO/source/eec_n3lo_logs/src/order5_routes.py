"""Recover original edge and cut valuations, and classify overlaps on the 29-cut graph."""

from order5_example import allcuts, evaluate
from chain import topology, instances
from common import freeze, read_result, RESULTS, save_result, digest
from graphs import shape, sep, canon_loop
from fan import grp, angular
from itertools import combinations, permutations, product
from collections import Counter, defaultdict
from functools import lru_cache
import numpy as np

names = ("B", "F", "G", "N0", "X0", "Xe", "Y0", "Ye")


def sides(word):
    l, r, hard, y, graph, V = topology(3)
    V = sorted(V)
    sign = dict(zip(names, map(int, word)), L=1, D=1, E=0, R=0)
    edges = [[], []]
    cross = []
    for i, j, _ in graph:
        if sign[i] != sign[j]:
            cross.append((i, j) if sign[i] else (j, i))
        else:
            edges[sign[i]].append((V.index(i), V.index(j)))
    return (
        V,
        cross,
        [
            (
                V.index(root),
                sum(1 << i for i, v in enumerate(V) if sign[v] == a),
                tuple(edges[a]),
                tuple(V.index(h[1 - a]) for h in cross),
            )
            for a, root in [(1, "L"), (0, "R")]
        ],
    )


@lru_cache(None)
def labels(block):
    n, l, U, F = block
    canonical = canon_loop(block)

    def types(h):
        return [
            tuple(sorted([0 for t in h[2] if j in t] + [m for t, m in h[3] if j in t]))
            for j in range(n)
        ]

    start = types(block)
    end = types(canonical)
    group = sorted(set(start))
    A = [[j for j in range(n) if start[j] == t] for t in group]
    B = [[j for j in range(n) if end[j] == t] for t in group]
    for choice in product(*(permutations(q) for q in B)):
        g = {p: q for orig, canon in zip(A, choice) for p, q in zip(orig, canon)}

        def tr(t):
            return tuple(sorted(g[j] for j in t))

        if (
            tuple(sorted(tr(t) for t in U)) == canonical[2]
            and tuple(sorted((tr(t), m) for t, m in F)) == canonical[3]
        ):
            return tuple(g[j] for j in range(n))
    raise AssertionError()


def identify(row, ray):
    key = freeze(row["key"])
    E, p, L = key
    assert not p
    n = row["n"]
    d = ray["delta"]
    m = len(grp(n, key)[0])
    assert m == n - 2
    c = ray["physical"][: m - 1] + [0]
    c = [j - min(c) for j in c]
    V, cross, raw = sides(row["word"])
    edge = {}
    seen = set()
    for side in raw:
        for j, (a, b) in enumerate(side[2]):
            x = sep(side, {j})
            if x:
                edge[V[a], V[b]] = d[E.index(x[0])]
        groups = []
        data = shape(side, groups)
        for block, edges in zip(data[1], groups):
            h = next(i for i, s in enumerate(L) if s == canon_loop(block) and i not in seen)
            seen.add(h)
            perm = labels(block)
            off = len(E) + sum(t[0] for t in L[:h])
            for j, (a, b) in enumerate(edges):
                edge[V[a], V[b]] = d[off + perm[j]]
    assert len(edge) + n == 17
    real = []
    for j, (a, b) in enumerate(cross[2:]):
        real.append([a, b, c[j]])
    return dict(virtual=sorted([a, b, t] for (a, b), t in edge.items()), cut=real)


def cofaces(rays, F):
    for i, j in combinations(range(len(rays)), 2):
        a, b = rays[i], rays[j]
        if a["slope"] != b["slope"]:
            continue
        meet = [Y[i] & Y[j] for Y in F]
        ok = [z.any() for z in meet]
        mask = np.ones(len(rays), dtype=bool)
        if not (ok[0] and ok[1] and all(ok[5:])):
            continue
        active = [0, 1] + list(range(5, len(F)))
        tieT = ok[2] and ok[3]
        tieW = ok[4] and not (a["axis"] or b["axis"])
        if not (tieT or tieW):
            continue
        if tieT:
            active.extend([2, 3])
        if tieW:
            active.append(4)
            mask &= np.array([not x["axis"] for x in rays], dtype=bool)
        for h in active:
            mask &= F[h][:, meet[h]].all(axis=1)
        ids = np.where(mask)[0].tolist()
        yield i, j, ids


from fan import rawweights, fmpz_mat


def face_dimension(P, F, i, j):
    meet = [Y[i] & Y[j] for Y in F]
    ok = [z.any() for z in meet]
    active = [0, 1] + list(range(5, len(P)))
    assert all(ok[h] for h in active)
    both = ok[2] and ok[3]
    if both:
        active.extend([2, 3])
    if ok[4]:
        active.append(4)
    assert both or ok[4]
    Y = []
    for h in active:
        S = P[h][meet[h]]
        Y.extend((S[1:] - S[0]).tolist())
    return P[0].shape[1] + 1 - (fmpz_mat(Y).rank() if Y else 0) - int(both and ok[4])


import sympy as sp
from fan import triples
from cuts import algebra


def keypair(i, j):
    return frozenset((i, j))


def edge_table(label):
    out = {}
    for t, edges in label.items():
        for a, b, x in edges:
            u = keypair(a, b)
            assert u not in out
            out[u] = t, x
    assert len(out) == 15
    return out


def kind(row, i):
    r = row["rays"][i]
    val = identify(row, r)
    word = row["word"]
    s = dict(zip(names, map(int, word)))
    T = edge_table(val)
    G = topology(3)[4][2:]

    def check(soft, near, hard):
        for a, b, x in G:
            edge_type, m = T[keypair(a, b)]
            v = "".join((a, b))
            if (a, b) in soft:
                assert m == (2 if edge_type == "virtual" else 1), (word, i, v, m)
            elif (a, b) in near:
                assert m == (1 if edge_type == "virtual" else 0), (word, i, v, m)
            else:
                assert (a, b) in hard and m == 0, (word, i, v, m)

    h = r["slope"]

    def types(chars):
        return "".join("L" if s[t] else "R" for t in chars)

    star = ""
    if h == 7:
        k = "all_soft"
        check(
            {(a, b) for a, b, g in G if g == -2},
            {(a, b) for a, b, g in G if g == -1},
            {(a, b) for a, b, g in G if g == 0},
        )
    else:
        assert (s["N0"], s["F"], s["G"]) == (1, 1, 0)
        h0 = {("L", "F"), ("G", "R")}
        t0 = {("L", "N0"), ("N0", "D"), ("E", "R")}
        if T[keypair("N0", "Ye")] != ("virtual", 1):
            assert s["X0"] == 1
            star = types(["Ye", "Xe", "Y0"])
            soft = {("N0", "Ye"), ("Ye", "Xe"), ("Ye", "Y0")}
            hard = h0 | {("F", "X0")}
            if h == 5:
                assert s["B"] == 0
                k = "Ye_hard"
                hard |= {("B", "G"), ("F", "B")}
            else:
                assert h == 6 and s["B"] == s["Y0"]
                k = "Ye_collinear"
            near = t0 | {("X0", "Xe"), ("Xe", "G"), ("Y0", "X0"), ("Y0", "B")}
            if h == 6:
                near |= {("F", "B"), ("B", "G")}
            check(soft, near, hard)
        else:
            assert h == 6 and (s["Ye"], s["Xe"]) == (1, 0)
            k = "Y0_collinear"
            star = types(["Y0", "X0", "B"])
            soft = {("Ye", "Y0"), ("Y0", "X0"), ("Y0", "B")}
            hard = h0 | {("Xe", "G")}
            near = t0 | {("N0", "Ye"), ("F", "X0"), ("X0", "Xe"), ("F", "B"), ("B", "G")}
            # The crossed Ye-Xe has longitudinal valuation 1, but carries
            # a finite-energy momentum collinear to the measured direction.
            assert T[keypair("Ye", "Xe")] == ("cut", 1)
            check(soft | {("Ye", "Xe")}, near, hard)
    return dict(kind=k, assignment=star, edges=val, slope=h)


def audit(base=RESULTS, write=True, check=True):
    rows = read_result("order5_example.json.gz", base)
    ref = {s: (n, s, k) for n, s, k in allcuts()}
    assert len(rows) == len(ref) == 29 and sorted(ref) == [x["word"] for x in rows]
    family = Counter()
    counts = Counter()
    marked = {}
    pairs = []
    names7 = []
    fallback = []
    for row in rows:
        word = row["word"]
        n = row["n"]
        key = freeze(row["key"])
        assert n == ref[word][0] and key == ref[word][2]
        rays = row["rays"]
        if check:
            assert digest(evaluate(ref[word], rays)) == digest(row)
        counts.update(r["slope"] for r in rays)
        if n == 3:
            r3, f3 = triples(key, 5)
            assert r3 == rays and row["conflicts"] is not None
            for i, j, I, h in row["conflicts"]:
                pairs.append(dict(word=word, i=i, j=j, ids=I, slope=rays[i]["slope"], earlier=h))
            continue
        marked[word] = {}
        for i in row["marked"]:
            a = kind(row, i)
            marked[word][str(i)] = a
            family[a["kind"]] += 1
            if a["slope"] == 7:
                names7.append(word)
        if row["conflicts"] is not None and not row["conflicts"]:
            continue
        rays, F = angular(n, key, 5, stored=rays)
        P = rawweights(n, key)[0]
        for i, j, ids in cofaces(rays, F):
            h = rays[i]["slope"]
            dim = face_dimension(P, F, i, j)
            p = min(ids, key=lambda y: rays[y]["slope"])
            info = dict(word=word, i=i, j=j, ids=ids, slope=h, dimension=dim)
            if rays[p]["slope"] < h:
                info.update(earlier=p)
            else:
                assert ids == [i, j] and h == 5 and dim == 2
                a, c = sorted([i, j], key=lambda y: y in row["marked"])
                assert a not in row["marked"] and marked[word][str(c)]["kind"] == "Ye_hard"

                def shift(u):
                    table = edge_table(identify(row, rays[u]))
                    vals = [table[keypair(x, y)] for x, y in [("F", "X0"), ("B", "G")]]
                    assert all(j == "virtual" for j, v in vals)
                    return [t for _, t in vals]

                q0, q1 = shift(c), shift(a)
                assert q0 == [0, 0] and sorted(q1) == [0, 1]
                info.update(shift_bounded=q1, shift_soft=q0, soft=c, bounded=a)
                fallback.append(info)
            pairs.append(info)
    assert counts == {1: 29, 2: 16, 3: 15, 4: 30, 5: 54, 6: 14, 7: 18}
    assert family == {"all_soft": 18, "Ye_hard": 7, "Ye_collinear": 7, "Y0_collinear": 7}
    assert set(names7) == {
        "".join(str(int(t in pieces[0][1])) for t in names) for _, pieces, _ in instances(3)
    }
    algebraic = algebra()["terms"]
    terms = {s: sp.sympify(q) for s, q in algebraic.items()}
    groups = {}
    for k in ["Ye_hard", "Ye_collinear", "Y0_collinear"]:
        records = {a["assignment"]: w for w, x in marked.items() for a in x.values() if a["kind"] == k}
        assert set(records) == set(terms)
        groups[k] = records
    for i in (1, 2):
        for x in "LR":
            assert sp.cancel(sum(y for s, y in terms.items() if s[i] == x)) == 0
    assert len(fallback) == 14
    for w in groups["Ye_hard"].values():
        assert sorted(p["shift_bounded"] for p in fallback if p["word"] == w) == [[0, 1], [1, 0]]
    summary = dict(
        cuts=len(rows),
        by_multiplicity={str(n): t for n, t in sorted(Counter(r["n"] for r in rows).items())},
        slopes={str(k): v for k, v in sorted(counts.items())},
        rays=sum(counts.values()),
        marked=dict(family),
        pairs=len(pairs),
        earlier=len(pairs) - len(fallback),
        adjacent_fives=len(fallback),
        shift_bounded=1,
        shift_soft=0,
        groups=groups,
        all_soft=sorted(names7),
        input_digest=digest(rows),
    )
    raw = dict(summary=summary, marked=marked, pairs=pairs)
    assert len(pairs) == 27
    if write:
        save_result("order5_routes.json.gz", raw, base)
        save_result("order5_summary.json", summary, base)
    print(summary)
    return raw


if __name__ == "__main__":
    import argparse
    from pathlib import Path

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    audit(p.parse_args().out)
