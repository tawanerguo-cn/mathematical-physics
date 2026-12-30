"""Endpoint fans of the extra collinear loop at m=9, section 121."""

import argparse
from collections import Counter
from functools import lru_cache
from itertools import combinations, product
from math import gcd
from pathlib import Path

from common import RESULTS, digest, read_result, save_result

H, J, A, B, S, Q = 1, 64, 4, 8, 2, 48
N = H | J
HARD = N | A | B


def level(m):
    h = m & HARD
    if not h:
        return 2
    if h & N and h & (A | B) or h & (A | B) == A | B:
        return 0
    if h == N or m & Q or h in (A, B) and m & S:
        return 1
    return 2


def records(base):
    q = read_result("ring7.json.gz", base)
    b = q["blocks"][6]
    match_hash = q["one_scale"]["tree_sha256"]
    profile = q["profiles"][6]
    assert profile[0] == [0, 1, 0, 0, 1, 1, 0]
    assert all(
        profile[1][i][j] == int(i in (0, 1, 6) and j in (0, 1, 6))
        for i, j in combinations(range(7), 2)
    )
    for il, ir, top, *c in b["hits"]:
        if top != 1:
            continue
        assert c == [0, 0, 1, 1, 1, 1]
        for ii, jj in product(b["sets"][il], b["sets"][ir]):
            (left,) = b["arms"][ii]
            right, g, d = b["arms"][jj]
            yield "ring", tuple(left), tuple(right), tuple(g), tuple(d), 0
    q = read_result("tree_fibre.json.gz", base)["7"]
    assert q["profiles"][6] == profile and digest(q["matches"]) == match_hash
    for pp, *row in q["matches"]:
        if pp != 6:
            continue
        assert q["profiles"][pp][0] == [0, 1, 0, 0, 1, 1, 0]
        a, c = tuple(row[:5]), tuple(row[5:10])
        for left, right in ((a, c), (c, a)):
            for mask in right:
                if level(mask) != 1:
                    continue
                yield "bubble", left, right, (), (), mask
                if mask.bit_count() == 2:
                    yield "triangle", left, right, (), (), mask


def config(left, right, g, d, mark):
    if mark:
        peak = mark
        ys = 0
        terms = [((), mark)]
        low = []
    else:
        i = d.index(1)
        j = len(d) - 1 - d[::-1].index(1)
        assert d[i : j + 1] == (1,) * (j - i + 1)
        peak = sum(g[i:j])
        ys = j - i + 1
        terms = [
            ((a - i, b - i), sum(g[a:b])) for a, b in combinations(range(i, j + 1), 2)
        ]
        low = [
            tuple((a - i, sum(g[min(a, t) : max(a, t)])) for a in range(i, j + 1))
            for t, p in enumerate(d)
            if not p
        ]
    assert (66 in left) + (66 in right) == 1
    if 66 in left and 2 in g:
        assert peak & 2 and peak & HARD in (A, B)
        far = peak & HARD
    else:
        parent = min(
            (v for v in (right if 66 in left else left) if v & S), key=int.bit_count
        )
        far = parent & HARD
        assert far in (0, A, B)
    family = "N" if peak & HARD in (H, J, N) else "R"
    recoil = peak & HARD if family == "R" else A
    if family == "R":
        assert recoil in (A, B)
        if not mark:
            assert peak & Q
    typ = "W" if not far else "D_same" if family == "R" and far == recoil else "D"

    def code(mask):
        h = mask & HARD
        if not h or level(mask) == 2:
            return (0, 0)
        assert level(mask) == 1
        if family == "N":
            assert not h & ~N
            return (int(h == N), h if mask & Q else 0)
        assert h == recoil
        return (int(typ == "D_same" and bool(mask & S)), int(bool(mask & Q)))

    hard_port = N if family == "N" else recoil
    # Every shifted interval of the loop and every shifted gap sees one and the same Y-arm.
    shifted = {
        m & Q
        for m in (*right, *(m for _, m in terms))
        if m & HARD and not (m & HARD & ~hard_port) and m & Q
    }
    assert len(shifted) <= 1
    if family == "R" or not peak & Q:
        assert sum(1 for m in (*left, *right) if m & HARD == N and m & Q) == 1
    terms = tuple((seq, *code(m)) for seq, m in terms if level(m) == 1)
    assert terms
    gaps = []
    for m in right:
        h = m & HARD
        if m == mark or level(m) != 1:
            continue
        if family == "N" and h & N:
            H0, C = code(m)
            if C:
                gaps.append((H0, C))
        if family == "R" and h == recoil and typ == "D_same":
            gaps.append(code(m))
    lo = tuple(tuple((i, m & HARD) for i, m in group if level(m) == 0) for group in low)
    assert all(lo)
    if family == "N":
        if not any(t[2] for t in terms):
            gaps = []
        else:
            assert any(t[1] for t in terms) or any(t[0] for t in gaps)
    if family == "R" and typ == "D_same":
        assert any(t[1] for t in terms) or any(t[0] for t in gaps)
        assert any(t[2] for t in terms) or any(t[1] for t in gaps)
    return family, typ, ys, terms, tuple(sorted(gaps)), lo, recoil


def forms(key, end):
    fam, _typ, _ys, terms, gaps, lo, _recoil = key
    # Each tuple lists factors X J T u, v_0...v_q, y_0...y_{p-1}.
    nv = len(gaps) + 1
    y0 = 4 + nv
    aa, bb = ((3,), ()) if end == A else ((), (3,))

    def pmask(m):
        k = (aa if m & A else ()) + (bb if m & B else ())
        if m & (A | B) == (A | B):
            k = ()
        if m & H:
            yield k + (0,)
        if m & J:
            yield k + (1,)
        if m & (A | B) == (A | B):
            yield (2,)

    LL = [tuple((i + y0,) + mu for i, m in group for mu in pmask(m)) for group in lo]
    hh = []
    cc = []

    def add(a, h, c):
        if h:
            hh.append(a)
        if c:
            if fam == "N":
                if c & H:
                    cc.append(a + (0,))
                if c & J:
                    cc.append(a + (1,))
            else:
                cc.append(a)

    for ij, h, c in terms:
        add((4,) + tuple(i + y0 for i in ij), h, c)
    # Normalize t by the sum P of active y-pairs before joining the other lengths.
    for s, (h, c) in enumerate(gaps):
        for ij, _, _ in terms:
            add((5 + s,) + tuple(i + y0 for i in ij), h, c)
    return tuple(hh), tuple(cc), tuple(LL)


def check(base):
    counts = Counter()
    examples = {}
    totals = Counter()
    for kind, *args in records(base):
        try:
            key = config(*args)
        except (ValueError, AssertionError):
            print(kind, args)
            raise
        counts[key] += 1
        examples.setdefault(key, args)
        totals[(kind, *key[:2])] += 1
    assert {
        name: sum(v for (k, *_), v in totals.items() if k == name)
        for name in ("ring", "bubble", "triangle")
    } == {"ring": 240966, "bubble": 31590, "triangle": 12294}
    return counts, examples, totals


BASE = (((0,), (1,)), ((1,), (2,)), ((0,), (2,)), ((0,), (1,), (2,)))


@lru_cache(None)
def axes(n, support):
    """Exact double description of a sequence of hypographs of minima."""

    def dot(row, vec):
        return sum(a * b for a, b in zip(row, vec))

    full = (1 << n) - 1
    rays = [(tuple(int(i == j) for j in range(n)), full ^ (1 << i)) for i in range(n)]
    dim = n
    for p in support:
        v = full + 1
        rays = [(vec + (dot(p[0], vec),), f | v) for vec, f in rays] + [
            ((0,) * dim + (-1,), full)
        ]
        dim += 1
        full |= v
        for a in p[1:]:
            v = full + 1
            full |= v
            sign = [dot(a, r) - r[-1] for r, f in rays]
            output = [(r, f if s else f | v) for (r, f), s in zip(rays, sign) if s >= 0]
            for i, x in enumerate(sign):
                if x <= 0:
                    continue
                for j, y in enumerate(sign):
                    if y >= 0:
                        continue
                    u, f = rays[i]
                    t, h = rays[j]
                    both = f & h
                    if both.bit_count() < dim - 2:
                        continue
                    if any(
                        (g & both) == both
                        for l, (_, g) in enumerate(rays)
                        if l != i and l != j
                    ):
                        continue
                    c = tuple(x * z - y * w for w, z in zip(u, t))
                    div = gcd(*c)
                    output.append((tuple(z // div for z in c), both | v))
            rays = output
    result = []
    for r, f in rays:
        if not any(r[:n]):
            continue
        assert all(min(dot(a, r) for a in p) == r[n + j] for j, p in enumerate(support))
        result.append(r[:n])
    assert all(min(x) >= 0 and gcd(*x) == 1 for x in result)
    assert len(set(result)) == len(result)
    return tuple(sorted(result))


@lru_cache(None)
def chart(nv, ny, forms0, iv, iy):
    HH, CC, LL = forms0
    n = 4 + nv + ny
    ids = [k for k in range(n) if k != 4 + iv and (iy is None or k != 4 + nv + iy)]

    def vectors(poly):
        vs = {tuple(m.count(k) for k in ids) for m in poly}
        return tuple(
            sorted(
                v
                for v in vs
                if not any(t != v and all(q <= z for q, z in zip(t, v)) for t in vs)
            )
        )

    ms = {vectors(p) for p in (HH, CC, *LL, *BASE) if p}
    data = []
    for r in axes(len(ids), tuple(sorted(p for p in ms if len(p) > 1))):
        w = [0] * n
        for i, t in zip(ids, r):
            w[i] = t

        def val(p, w=w):
            return min((sum(w[t] for t in m) for m in p), default=0)

        data.append((tuple(w), val(HH), val(CC), tuple(val(p) for p in LL)))
    return tuple(data)


def audit(base):
    cs, examples, totals = check(base)
    rows = []
    samples = {}
    tested = Counter()
    for key in sorted(cs):
        fam, typ, ny, _terms, gaps, _lo, recoil = key
        nv = len(gaps) + 1
        row = Counter()
        for end in (A, B):
            f = forms(key, end)
            for iv, iy in product(range(nv), range(ny) if ny else [None]):
                row["charts"] += 1
                for w, h, c, ls in chart(nv, ny, f, iv, iy):
                    x, jj, t, u, v = w[:5]
                    root = 7 * (x + jj) - v
                    l0 = x + jj + t - u
                    if fam == "N":
                        b = (
                            root
                            + 3 * t
                            - u
                            + (5 * h - 4 * c if f[1] else h - 4 * min(x, jj))
                        )
                        lm = l0 + (h - c if f[1] else -min(x, jj))
                    else:
                        b = (
                            root
                            - 5 * min(x, jj)
                            + 4 * t
                            - (1 if end == recoil else 2) * u
                            + c
                        )
                        lm = l0 - min(x, jj) + (c - h if typ == "D_same" else 0)
                    row["axes"] += 1
                    if b:
                        row["nonzero_b"] += 1
                    elif not any((x, jj, t, u, v, h, c, *ls)):
                        assert not lm and any(w[5:])
                        row["positive"] += 1
                    else:
                        assert fam == "R" and typ == "D_same" and lm != 0
                        row["lambda_only"] += 1
                        samples.setdefault(
                            "lambda_only",
                            {
                                "key": key,
                                "source": examples[key],
                                "end": end,
                                "iv": iv,
                                "iy": iy,
                                "w": w,
                                "H": h,
                                "C": c,
                                "L": ls,
                                "b": b,
                                "lam": lm,
                            },
                        )
        tested.update(row)
        rows.append([key, cs[key], dict(row)])
    assert len(rows) == 1882 and tested["charts"] == 16020 and tested["axes"] == 196400
    assert tested["lambda_only"] == 4708
    return {
        "records": [[k, f, t, n] for (k, f, t), n in sorted(totals.items())],
        "keys": len(rows),
        "totals": dict(tested),
        "examples": samples,
        "supports": rows,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    parser.add_argument("--source", type=Path, default=RESULTS)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    obj = audit(args.source)
    name = "m9_virtual.json.gz"
    if args.check:
        assert digest(read_result(name, args.out)) == digest(obj)
    else:
        save_result(name, obj, args.out)
    print(obj["records"])
    print(obj["keys"], obj["totals"], digest(obj))


if __name__ == "__main__":
    main()
