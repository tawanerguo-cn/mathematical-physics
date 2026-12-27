"""Test the specified order-six Y profiles with two adjacent collinear ports.

This is a local problem in a labelled family, not an enumeration at order six.
Use fixed hard trees and put the parent Y attachment on the left by reflection.
"""

import argparse
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import product
from pathlib import Path

from common import RESULTS, digest, freeze, save_result
import tree_routes as tr
from tree_routes import L, R, J, H, A, B, N, HARD, parent, cores
import witness5 as w5

# H is the second collinear hard leaf, called k in the note.
MARK = [("P", "W"), ("Q", "Z")]


def styles():
    # Slots 0/1 before and after U_A, 2/3 for U_B, 4 for nS, 5/6 for Sa,Sb.
    for i, j in product(range(7), repeat=2):
        for rev in range(1 + int(i == j)):
            v = [""] * 7
            v[i] = "W"
            v[j] += "Z"
            if rev:
                v[i] = "ZW"
            yield tuple(v)


def kind(slots):
    return ("D+" if slots[0] else "D-" if slots[1] else "W" if slots[5] else ".") + (
        "D+" if slots[2] else "D-" if slots[3] else "W" if slots[6] else "."
    )


def code(slots):
    return "/".join(
        [slots[0] + "a" + slots[1], slots[2] + "b" + slots[3], *(v or "-" for v in slots[4:])]
    )


def graph(slots, place, left, right):
    fixed = {"n": L}
    edges = {}

    def add(u, v, d):
        assert u != v and (v, u) not in edges and (u, v) not in edges
        edges[u, v] = d

    def node(t, m):
        return t + str(m)

    def end(t, m):
        return node(t, parent(left if t == L else right, m, HARD))

    for side, core in ((L, left), (R, right)):
        for m in (*core, HARD):
            fixed[node(side, m)] = side
        for m in core:
            u, v = end(side, m), node(side, m)
            if side == L and m == N and place == "N":
                add(u, "n", 1)
                add("n", v, 1)
            else:
                add(u, v, int(m == N))
    paths = []
    mids = [
        slots[0] + "a" + slots[1],
        slots[2] + "b" + slots[3],
        ("n" if place == "j" else "") + "P",
        ("n" if place == "k" else "") + "Q",
    ]
    for leaf, mid in zip((A, B, J, H), mids):
        v = [end(L, leaf), *mid, end(R, leaf)]
        path = list(zip(v, v[1:]))
        paths.append(path)
        for i, j in path:
            add(i, j, 2 if ("P" in (i, j) or "Q" in (i, j)) else 1)
    soft = []
    for s, t, seq in zip("nSS", "Sab", slots[4:]):
        v = s + seq + t
        for i, j in zip(v, v[1:]):
            add(i, j, 2)
            soft.append((i, j))
    roots = node(L, HARD), node(R, HARD)
    deg = Counter(v for e in [*edges, *MARK] for v in e)
    assert len(deg) == 14 and len(edges) == 18
    assert all(k == (2 if v in roots else 3) for v, k in deg.items())
    return fixed, roots, paths, soft, edges


def cuts(g):
    fixed, roots, paths, soft, edges = g
    for flags in product("LR", repeat=5):
        c = dict(fixed, **dict(zip("PQSab", flags)))
        for m, n in MARK:
            c[n] = R if c[m] == L else L
        x = [e for e in edges if c[e[0]] != c[e[1]]]
        across = []
        for p in paths:
            cr = [e for e in p if e in x]
            if len(cr) != 1 or c[cr[0][0]] != L:
                break
            across += cr
        if len(across) < 4:
            continue
        across.extend(e for e in soft if e in x)
        assert set(x) == set(across)
        sides = []
        for side, root in zip("LR", roots):
            points = {v for v in c if c[v] == side}
            internal = [(i, j, -d) for (i, j), d in edges.items() if i in points and j in points]
            seen = {root}
            for _ in internal:
                for i, j, d in internal:
                    if i in seen or j in seen:
                        seen.update((i, j))
            if seen != points:
                break
            at = [i if i in points else j for i, j in [*MARK, *across]]
            sides.append((root, points, internal, at))
        if len(sides) != 2:
            continue
        assert len(x) <= 6
        yield "".join(flags), sides, [0, 0] + [1] * (len(x) - 2), across


def distinct_arms():
    for ai, bi in product((0, 1, 5), (2, 3, 6)):
        z = [""] * 7
        z[ai] = "W"
        z[bi] = "Z"
        yield tuple(z)


def good6(s, word):
    return (bool(s[5]) or word[0] != word[3]) and (bool(s[6]) or word[1] != word[4])


def signcheck(s, g, word, sides, c, across, rankcheck=True):
    u = len(c) - 4
    order, marks, spec = tr.values(sides, c)
    target = (0, -2 * (2 - u), -u, -u - 2, -1, -1, -u - 3)
    assert target == order and marks == ((1, 1), (1, 1)), (code(s), word, order, marks)
    assert spec == (1, 1, 2, 2) + (2,) * u == tuple(g[-1][e] for e in across)
    split = [i for i in range(2) if not s[5 + i] and word[i] == word[3 + i]]
    assert (not split) == bool(good6(s, word))
    if rankcheck:
        chk = tr.test_direction(sides, c, 6)
        assert chk == dict(
            dim=18,
            rank=17 - len(split),
            corank=1 + len(split),
            slope=11,
            mD=-u,
            mU=-2 * (2 - u),
            mK=-u - 2,
            tie=True,
        ), (s, word, chk)
    for i in split:
        for step in (-1, 1):
            changed = []
            for root, pts, internal, at in sides:
                mods = [
                    (v, w, 10 * d + step * int(bool(set((v, w)) & set(MARK[i]))))
                    for v, w, d in internal
                ]
                assert sum(j != 10 * h for (_, _, h), (_, _, j) in zip(internal, mods)) == 1
                changed.append((root, pts, mods, at))
            v, _, spectral = tr.values(changed, [10 * t for t in c], 10)
            shift = (0, 0, 0, 1, int(i == 0), int(i == 1), 1)
            assert v == tuple(10 * t + step * k for t, k in zip(target, shift))
            assert spectral[i] == 10 + max(-step, 0)
    return not split


def anchored6(sides, c, y):
    n = len(y)
    hard = {2, 3}
    soft = set(range(6, n))
    assert c == [0, 0, 1, 1] + [1] * (n - 6)
    assert y[2][3] <= 0 and y[0][1] <= 2
    for m, j in enumerate((4, 5)):
        assert y[m][j] == 2 and max(y[j][t] for t in hard) <= 0
        assert y[m][9 - j] <= 1
        assert all(y[m][t] <= 1 + c[t - 2] for t in range(2, n))
    assert y[4][5] <= 1
    assert all(y[t][i] <= 1 for i in soft for t in range(2, 6))
    assert all(y[i][j] <= 2 for i in soft for j in soft if i != j)
    seen = hard.copy()
    for _ in soft:
        seen.update(k for k in soft - seen if any(y[k][i] == 1 + c[i - 2] for i in seen))
    assert soft <= seen
    # Pure soft segments must carry every independent cycle.
    total = 0
    for root, points, edges, at in sides:
        comp = {v: v for v in points}
        cycles = 0
        for v, w, t in edges:
            if t == -2 and not set((v, w)) & set("PQ"):
                continue
            i, j = comp[v], comp[w]
            if i == j:
                cycles += 1
            else:
                for p in points:
                    if comp[p] == j:
                        comp[p] = i
        assert cycles == 0
        total += len(edges) + 1 - len(points)
    assert total == 8 - n


@lru_cache(None)
def forest_tables(r):
    import numpy as np

    records = w5.forests(r)
    edge = []
    D = []
    mix = []
    W = []
    for a, (f, roots, d) in enumerate(records):
        edge.append([r * r if j < 0 else i * r + j for i, j in enumerate(f)])
        D.append(d)
        for i, j in enumerate(roots):
            mix.append((a, i, j))
            W.append(tuple(q + (m == i) for m, q in enumerate(d)))
    return (np.array(edge, dtype=np.int32).T, D, np.array(mix, dtype=np.int32).T, W)


@lru_cache(None)
def support(y):
    import numpy as np

    r = len(y) - 2
    c = (0, 0) + (1,) * (r - 2)
    e = tuple(tuple(int(i == j) for i in range(r)) for j in range(r))
    T = [tuple(e[i] for i in reversed(range(r)) if y[j][i + 2] - c[i] == 1) for j in (0, 1)]
    assert all(T)
    cost = np.array([y[i + 2][j + 2] - c[j] for i in range(r) for j in range(r)] + [0], dtype=np.int32)
    edge, fd, (idx, row, col), fw = forest_tables(r)
    D = sum(cost[t] for t in edge)
    W = (
        D[idx]
        + np.array(y[1][2:], dtype=np.int32)[row]
        + np.array(y[0][2:], dtype=np.int32)[col]
        - np.array(c, dtype=np.int32)[row]
    )
    assert D.max() == r - 4 and y[0][1] < 3 and W.max() == r - 1
    # The direct term D*Y12 never wins here.
    return (
        e[:2],
        *T,
        tuple(sorted({fd[i] for i in np.flatnonzero(D == r - 4)})),
        tuple(sorted({fw[i] for i in np.flatnonzero(W == r - 1)})),
    )


def template_block(slots, rankcheck=True, check=signcheck):
    byid = []
    freq = Counter()
    gset = {}
    for place, l, r in product("jkN", cores(), cores()):
        if N not in l:
            continue
        g = graph(slots, place, l, r)
        words = []
        for word, sides, c, across in cuts(g):
            ok = check(slots, g, word, sides, c, across, rankcheck=rankcheck)
            if not ok:
                freq["not_extreme"] += 1
                continue
            y = w5.green(sides, c)
            anchored6(sides, c, y)
            idx = gset.setdefault(y, len(gset))
            freq[str(len(c) + 2)] += 1
            words.append((word, idx))
        byid.append((place, l, r, words))
    return code(slots), dict(freq), byid, list(gset)


def compute(reference=None, jobs=1, rankcheck=True):
    return run_cases(list(distinct_arms()), template_block, reference, jobs, rankcheck)


def run_cases(slots, worker, reference, jobs, rankcheck):
    if jobs <= 1:
        data = [worker(s, rankcheck=rankcheck) for s in slots]
    else:
        from concurrent.futures import ProcessPoolExecutor

        with ProcessPoolExecutor(max_workers=jobs) as pool:
            todo = [pool.submit(worker, s, rankcheck) for s in slots]
            data = []
            for u in todo:
                v = u.result()
                print("checked", v[0], v[1], flush=True)
                data.append(v)
    ys = sorted({y for code0, cnt, z, gs in data for y in gs})
    print("Green matrices", len(ys), Counter(map(len, ys)), flush=True)
    q = {y: support(y) for y in ys}
    print("support matrices", len(set(q.values())), flush=True)
    rec = []
    weights = []
    slacks = []
    clear = []
    n_uniq = Counter()
    ids = {}
    for i, key in enumerate(sorted(set(q.values()))):
        n = 2 + len(key[0][0])
        n_uniq[str(n)] += 1
        if reference is not None:
            ref = reference["witnesses"][i]
            assert freeze(ref["supports"]) == key
            ws = list(map(Fraction, ref["weights"]))
        else:
            ws = w5.solve(key)
        if not ws:
            raise ValueError(("No positive weights", key))
        w = w5.verify(key, ws)
        T, C1, C2, D, W = w
        weights.append(min(ws))
        slacks.extend((T - W, T + C1 - 1, T + C2 - 1))
        clear.append((n - 2) * D + C1 + C2 + (n - 1) * W)
        ids[key] = i
        rec.append(dict(n=n, supports=key, weights=list(map(str, ws)), totals=list(map(str, w))))
    census = {}
    total = Counter()
    labels = []
    for name, cnt, block, gs in data:
        census[name] = cnt
        total.update(cnt)
        for place, l, r, words in block:
            labels.append((name, place, l, r, [(word, ids[q[gs[i]]]) for word, i in words]))
    return dict(
        census=census,
        totals=dict(total),
        templates=len(labels),
        distinct_green=len(ys),
        distinct_support=len(rec),
        supports_by_n=dict(n_uniq),
        smallest_weight=str(min(weights)),
        smallest_slack=str(min(slacks)),
        max_clear=str(max(clear)),
        witnesses=rec,
        labels=labels,
        green_digest=digest(ys),
        support_digest=digest(sorted(ids)),
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, default=RESULTS)
    ap.add_argument("--jobs", type=int, default=3)
    cfg = ap.parse_args()
    result = compute(jobs=cfg.jobs)
    save_result("double_routes.json.gz", result, cfg.out)
    print({k: v for k, v in result.items() if k not in ("labels", "witnesses")})
