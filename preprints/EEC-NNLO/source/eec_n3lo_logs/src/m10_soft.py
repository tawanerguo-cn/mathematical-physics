"""Spectral restrictions for connected wide soft kernels at the sixth order.

Use true negative momenta for the cut lines. Neither the choice of a Schur
pivot nor the order of the corresponding mass integrals enters the test.
"""

from collections import Counter
from functools import lru_cache
from itertools import permutations, product
from pathlib import Path
import argparse
import numpy as np
import m10_routes
from fan import fan, fmpz_mpoly_ctx, fmpz_mat
from common import RESULTS, read_result, save_result, digest

NAME = "m10_soft.json.gz"


def decode(base, source="W"):
    """Keep the two external roots separate, then forget only fixed hard data."""
    data = read_result("m10_routes.json.gz", base)
    cnt = Counter()
    reps = {}
    for x in m10_routes.classes(data):
        if x["shape"] == "I+Y" or x["source"] != source:
            continue
        roles = x["roles"]
        e = tuple((a, b) for a, b, d in x["edges"] if d == 2 and a and b)
        nodes = sorted({k for p in e for k in p})

        def name(i):
            z = roles[i]
            if i == 1:
                return "s"
            if z == 200:
                return "I"
            if z == 42:
                return "A"
            if z == 44:
                return "B"
            return "N" if (z - 60) % 16 in (1, 8, 9) else "Z"

        letters = "".join(name(i) for i in nodes)
        if letters.count("B") > letters.count("A"):
            letters = letters.translate(str.maketrans("AB", "BA"))
        assert letters.count("B") == 1 and letters.count("A") in (1, 2)
        assert letters.count("N") in (1, 2)
        assert letters.count("Z") <= 1 and letters.count("s") == int(source == "W")
        irows = tuple((nodes.index(i), nodes.index(j)) for i, j in e)
        if source == "D":
            dr = [v if u == 1 else u for u, v, c in x["edges"] if 1 in (u, v) and c == 1]
            same = [k for k in dr if roles[k] in (42, 44)]
            assert len(dr) == 2 and same and len({roles[k] for k in same}) == 1
            assert all(not (x["boundary"] >> k) & 1 for k in same)
        cache = {}
        for typ, items in enumerate((x["actual"], x["extra"])):
            for s, *_ in items:
                if source == "D":
                    assert any(not ((s >> k ^ s >> 1) & 1) for k in same)
                vals = tuple((s >> k) & 1 for k in nodes)
                if vals in cache:
                    key = cache[vals]
                else:
                    key = cache[vals] = canon(letters, irows, vals)
                cnt[(key, typ)] += 1
                reps.setdefault((key, typ), [x["index"], s])
    return cnt, reps


@lru_cache(None)
def canon(letters, edges, side):
    loc = lambda c: tuple(i for i, z in enumerate(letters) if z == c)
    # With two A leaves, retain their true cumulative times (first + increment
    # on one side, or two independent times when the cut is between them).
    aa = loc("A")
    rel = 0
    if len(aa) > 1:
        if side[aa[0]] == side[aa[1]]:
            rel = 1
            if not side[aa[0]]:
                aa = aa[::-1]
        else:
            assert side[aa[0]] and not side[aa[1]]
    orders = [(aa,)]
    if len(aa) > 1 and not rel:
        orders = [tuple(permutations(aa))]
    bb = loc("B")
    outer = [a + bb for a in orders[0]]
    if len(aa) == 1:
        outer.append(bb + aa)
    key = None
    for take, j, h in product(outer, permutations(loc("N")), permutations(loc("I"))):
        seq = take + j + loc("Z") + loc("s") + h
        idx = {old: new for new, old in enumerate(seq)}
        mapped = tuple(sorted((*sorted((idx[i], idx[k])), side[i] ^ side[k]) for i, k in edges))
        cand = (
            "".join(letters[i] for i in seq).replace("BA", "AB")
            if len(aa) == 1
            else "".join(letters[i] for i in seq),
            rel,
            mapped,
        )
        if key is None or cand < key:
            key = cand
    return key


def det(m, one):
    if not m:
        return one
    return sum(
        (-1) ** i * x * det([row[:i] + row[i + 1 :] for row in m[1:]], one)
        for i, x in enumerate(m[0])
        if x
    )


def adj(m, one):
    return [
        [
            (-1) ** (i + j) * det([r[:i] + r[i + 1 :] for r in m[:j] + m[j + 1 :]], one)
            for j in range(len(m))
        ]
        for i in range(len(m))
    ]


def kernel(key, float_n=False, slot=None):
    letters, rel, edges = key
    leaves = [i for i, l in enumerate(letters) if l not in "sI"]
    inner = [i for i, l in enumerate(letters) if l in "sI"]
    nv = len(inner)
    a = [i for i, l in enumerate(letters) if l == "A"]
    b = letters.index("B")
    n = [i for i, l in enumerate(letters) if l == "N"]
    s = letters.find("s")
    m = len(edges)
    un = [i for i, t in enumerate(edges) if not t[2]]
    cut = [i for i, t in enumerate(edges) if t[2]]
    assert m - nv == 3 and len(cut) <= 3 and len(un) >= nv
    d = m - 1 + len(a) + int(float_n and len(n) == 2) + int(slot is not None)
    ctx = fmpz_mpoly_ctx.get(tuple(f"x{i}" for i in range(d)))
    var = ctx.gens()
    one = var[0] ** 0
    zero = one * 0

    def mul(parts):
        p = one
        for f in parts:
            p *= f
        return p

    def val():
        return [zero] * len(letters)

    ids = {j: i for i, j in enumerate(un[:-1] + cut)}
    al = {j: var[ids[j]] if j in ids else one for j in un}
    y = {j: var[ids[j]] for j in cut}
    lengths = {i: var[m - 1 + k] for k, i in enumerate(a)}
    if rel:
        lengths[a[1]] = lengths[a[0]] + lengths[a[1]]
    lengths[b] = one
    if slot is not None:
        line, u = slot
        ds = var[m - 1 + len(a)]
        ts = (lengths[line[u - 1]] if u else zero) + ds
        for i in line[u:]:
            lengths[i] = lengths[i] + ds
    for i in n:
        lengths[i] = one
    if float_n and len(n) == 2:
        lengths[n[1]] = var[-1]
    for i in leaves:
        lengths.setdefault(i, zero)
    D = mul(al.values())
    lap = [val() for _ in letters]
    for j in un:
        u, v, _ = edges[j]
        w = D / al[j]
        for i, k in ((u, v), (v, u)):
            lap[i][i] = lap[i][i] + w
            lap[i][k] = lap[i][k] - w
    block = [[lap[i][k] for k in inner] for i in inner]
    den = det(block, one)
    U = den / D ** (nv - 1)
    assert U
    inv = adj(block, one)
    # G=U L_II^{-1}, P=U harmonic measure (including boundary data).
    G = [val() for _ in letters]
    P = [val() for _ in letters]
    for i in leaves:
        P[i][i] = U
    for ii, i in enumerate(inner):
        for jj, j in enumerate(inner):
            G[i][j] = D * inv[ii][jj] / D ** (nv - 1)
        for l in leaves:
            P[i][l] = -sum(G[i][j] * lap[j][l] for j in inner) / D
    c = {
        (i, j): -sum(lap[i][k] * P[k][j] for k in range(len(letters))) / D
        for i in leaves
        for j in leaves
        if i != j
    }

    def endpoints(j):
        return edges[j][:2]

    g = {(i, j): sum(G[k][l] for k in endpoints(i) for l in endpoints(j)) for i in cut for j in cut}

    def outer(i, k):
        return sum(P[j][k] for j in endpoints(i))

    def drv(u, L):
        return sum(outer(u, k) * lengths[k] for k in L)

    ka = {i: drv(i, a) for i in cut}
    kb = {i: drv(i, [b]) for i in cut}
    ell = {i: ka[i] + kb[i] + sum(g[i, j] * y[j] for j in cut) for i in cut}
    mat = [[int(i == j) * ell[i] - g[i, j] * y[j] for j in cut] for i in cut]
    detq = det(mat, one)
    adjq = adj(mat, one)
    K = {(i, j): y[i] * adjq[u][v] for u, i in enumerate(cut) for v, j in enumerate(cut)}
    live = a + [b]
    CY = sum(c[i, j] * lengths[i] * lengths[j] for i in live for j in n) + sum(
        drv(i, n) * y[i] for i in cut
    )
    if s >= 0:
        CS = sum(P[s][i] * lengths[i] for i in live) + sum(
            y[i] * sum(G[k][s] for k in endpoints(i)) for i in cut
        )
    else:
        CS = U if slot is None else U * ts
    CT = sum(c[i, b] * lengths[i] for i in a) * detq + sum(
        ka[i] * K[i, j] * kb[j] for i in cut for j in cut
    )
    return locals()


def support(p):
    pairs = list(p.terms())
    assert pairs and all(c > 0 for t, c in pairs), p
    return np.asarray([tuple(map(int, t)) for t, c in pairs], dtype=np.int64)


def slots(key):
    letters, r, _ = key
    for line in [(0, 1), (2,)] if r else [(j,) for j in range(letters.index("B") + 1)]:
        for pos in range(len(line) + 1):
            yield line, pos


def rank_difference(supp):
    data = [p[1:] - p[0] for p in supp if len(p) > 1]
    if not data:
        return 0
    return fmpz_mat(np.vstack(data).tolist()).rank()


def analyze(K):
    un, cut, ids, a = map(K.get, ("un", "cut", "ids", "a"))
    letters, rel, edges = K["key"]
    d = K["d"]
    m = len(edges)
    primary = [K[name] for name in ("U", "detq", "CY", "CT", "CS")] + list(K["ell"].values())
    assert all(primary)
    raw = list(map(support, primary))
    # The optional cumulative powers have to be included even if zero.
    ex = [support(p) for p in K["lengths"].values() if p and len(p) > 1]
    S = [p for p in raw if len(p) > 1] + ex
    plain = raw[:5] + ex
    assert rank_difference(S) == d
    defect = d - rank_difference(plain)
    R, _ = fan(S)
    val = lambda p: (R @ p.T).min(axis=1)
    vu, vd, vy, vt, vs, *vell = map(val, raw)
    mvY = vy - vu
    mvT = vt - vu - vd
    mvS = vs - vu
    wa = mvY - mvT
    wl = wa + mvY
    wf = -wa - mvS
    wy = (
        np.column_stack([R[:, ids[j]] - mvY for j in cut])
        if cut
        else np.empty((len(R), 0), dtype=np.int64)
    )
    w_alpha = np.column_stack([wl + R[:, ids[j]] if j in ids else wl for j in un])
    w_t = R[:, m - 1 : m - 1 + len(a) + int(K["slot"] is not None)] + wa[:, None]
    w_t = np.column_stack([w_t, wa])
    wu = vu + wl * (len(un) - K["nv"])
    wq = vd - vu * len(cut) + wa * len(cut)
    dh = wy.sum(axis=1) - wq - wu
    assert np.array_equal(dh, R[:, len(un) - 1 : m - 1].sum(axis=1) - vd + vu * (len(cut) - 1) - 3 * wl)
    relevant = (dh == 0) & (wf == 0)
    polar = np.flatnonzero(relevant)
    wr = np.column_stack([v - vu + wa - wy[:, i] for i, v in enumerate(vell)]) if vell else wy.copy()
    assert not np.any(wu[relevant]) and not np.any(wq[relevant])
    assert not np.any(wy[relevant]), (K["key"], K["slot"], wy[relevant])
    cost = np.column_stack([w_alpha, w_t])
    assert np.all(cost[relevant] >= 0) and np.all(cost[relevant].sum(axis=1) == 1)
    assert np.all(wr[relevant] >= 0)
    # Cut covariance and derivatives of a real negative-component moment.
    for (i, j), numerator in K["K"].items():
        if not numerator:
            continue
        w = val(support(numerator)) + vu - vd - wl
        assert np.all(w[relevant] >= 0)
        assert np.all((w - wy[:, cut.index(i)])[relevant] >= 0)
    pure = [[int(i), int(np.argmax(cost[i]))] for i in polar]
    counts = Counter("a" if j < len(un) else "t" for _, j in pure)
    # Include the matrix of exponent pairs for every ray, not only the zeroes.
    return dict(
        dim=d,
        defect=defect,
        raw=digest([p.tolist() for p in raw + ex]),
        directions=R.tolist(),
        powered=np.column_stack([dh, wf]).tolist(),
        pure=pure,
        positive=[counts["a"], counts["t"]],
    )


def compute(base=RESULTS):
    totals = {}
    cases = {}
    for mode in ("W", "D"):
        cnt, reps = decode(base, mode)
        count = Counter()
        cases[mode] = []
        for (key, typ), num in sorted(cnt.items()):
            record = dict(key=key, extra=typ, n=num, sample=reps[key, typ], tests=[])
            count["patterns"] += 1
            count["original" if not typ else "extra"] += num
            positions = [None] if mode == "W" else list(slots(key))
            for pos in positions:
                q = analyze(kernel(key, False, pos))
                assert bool(q["defect"]) == bool(typ)
                count["systems"] += 1
                count["rank_defect_" + str(q["defect"])] += 1
                count["directions"] += len(q["directions"])
                count["alpha"] += q["positive"][0]
                count["time"] += q["positive"][1]
                record["tests"].append([pos, q])
            cases[mode].append(record)
        totals[mode] = dict(count)
    return dict(totals=totals, cases=cases)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--base", type=Path, default=RESULTS)
    ap.add_argument("--out", type=Path, default=RESULTS)
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args()
    data = compute(args.base)
    if args.check:
        assert digest(data) == digest(read_result(NAME, args.out))
    else:
        save_result(NAME, data, args.out)
    print(data["totals"], digest(data))
