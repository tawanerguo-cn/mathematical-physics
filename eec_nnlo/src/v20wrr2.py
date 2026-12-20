"""Positive-ray alphabet witnesses for the three-particle RR Mellin face.

Label order y0, y1, y2, yH, t.  In dimension 5 the hard coordinate is
V = y2 + t, *not* y2.  All entries in the witness are exact integers.
"""
if __name__ == "__main__":
    from v20rfseven_guard import install
    install(880)

from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, permutations
from math import gcd
from pathlib import Path
import ast
import json

RESULTS = Path(__file__).resolve().parents[1] / "results"


def arrangement(E):
    """Initial coordinate, total, twisted and support-dependent hyperplanes."""
    d = 4 + int(7 in E)
    assert (d == 5 and 6 not in E) or (d == 4 and 5 in E and 6 in E)
    L = {1 << i for i in range(d)} | {(1 << d) - 1}
    if d == 5:
        L.add(19)  # y0+y1+t
        if 5 in E:
            L.add(17)  # y0+t
    for m in E:
        if m < 8:
            continue
        v = (m & 7) | (8 if (m & 24) == 24 else 0)
        if d == 5 and v & 4:
            v |= 16
        assert 0 < v < 1 << d
        L.add(v)
    return tuple(sorted(L))


def row(v, d):
    return tuple((v >> i) & 1 for i in range(d))


def primitive(V):
    g = gcd(*V)
    if not g:
        return ()
    if next(c for c in V if c) < 0:
        g = -g
    return tuple(c // g for c in V)


def eliminate(A, i):
    """Retain constants, coefficients at x_i=0 and all two-by-two resultants."""
    T = {r for r in A if not r[i]}
    P = [r for r in A if r[i]]
    assert tuple(int(k == i) for k in range(len(P[0]))) in P
    for r, s in combinations(P, 2):
        u = primitive(tuple(r[i]*v - s[i]*w for w, v in zip(r, s)))
        if u:
            T.add(u)
    return frozenset(T)


def intersections(initial, d):
    out = {(): initial}
    for k in range(1, d - 1):
        for S in combinations(range(d), k):
            parts = [eliminate(out[tuple(j for j in S if j != i)], i) for i in S]
            out[S] = frozenset.intersection(*parts)
    return out


def tangents(A, i, outer):
    """Only the last nonzero outer coordinate survives lexicographic limits."""
    T = {}
    for u in A:
        if not u[i]:
            continue
        j = next((j for j in reversed(outer) if u[j]), None)
        if j is None:
            continue
        if abs(u[i]) != abs(u[j]):
            return None
        c = -u[j] // u[i]
        if T.setdefault(j, c) != c:
            return None
    return T


def check_twist(M, d):
    beta = {1: 2, 2: 2, 4: 2, 8: 1, 15: -7} if d == 4 else {
        1: 3, 2: 3, 4: 2, 8: 1, 16: -1, 19: -1, 31: -7}
    assert not set(beta).difference(M)
    assert sum(beta.values()) == 0
    for s in range(1, (1 << d) - 1):
        if sum(b for v, b in beta.items() if v & s == v):
            continue
        assert d == 5 and s == 24
        assert not any(v & s == v and v.bit_count() > 1 for v in M)


@lru_cache(None)
def solve(M):
    d = M[-1].bit_length()
    check_twist(M, d)
    first = frozenset(row(m, d) for m in M)
    for use_intersection in (False, True):
        I = intersections(first, d) if use_intersection else None
        for p in permutations(range(d)):
            stages = []
            A = first
            for k, i in enumerate(p[:-1]):
                if use_intersection:
                    A = I[tuple(sorted(p[:k]))]
                T = tangents(A, i, p[k+1:])
                if T is None:
                    break
                if any(abs(c) > 1 for r in A for c in r):
                    break
                stages.append([len(A), sorted(T.items())])
                if not use_intersection:
                    A = eliminate(A, i)
            else:
                return dict(d=d, order=p, intersection=use_intersection, stages=stages)
    raise AssertionError(M)


def run():
    src = json.loads((RESULTS / "v20rpair_faces.json").read_text(encoding="utf8"))
    states = {ast.literal_eval(k): n for k, n in src["p0_n0"].items()}
    assert all(p >= 1 and n >= 1 for p, n in states)
    groups = defaultdict(list)
    for E, colors, faces in src["rows"]:
        groups[arrangement(E)].append(E)
    counts, ng, signs = Counter(), Counter(), Counter()
    plans = []
    for M, terms in sorted(groups.items()):
        plan = solve(M)
        d, mode = plan["d"], plan["intersection"]
        key = f"d{d}_" + ("intersection" if mode else "direct")
        counts[key] += len(terms)
        ng[key] += 1
        for _, T in plan["stages"]:
            for _, sign in T:
                signs[str(sign)] += len(terms)
        plans.append(dict(forms=M, supports=sorted(terms), **plan))
    summary = dict(supports=sum(counts.values()), arrangements=len(groups),
                   supports_by_method=dict(sorted(counts.items())),
                   arrangements_by_method=dict(sorted(ng.items())),
                   scale_signs=dict(signs), source_rows=sum(states.values()),
                   min_n0=min(n for _, n in states), min_p0=min(p for p, _ in states))
    assert summary["supports"] == src["incidences"] == 693
    out = dict(summary=summary,
               labels=["y0", "y1", "y2", "yH", "t"],
               convention=("forms are subset bitmasks in this label order. The final order "
                           "index is the gauge fixed to 1. Stages list the number of forms "
                           "and [dominant outer index, signed leading root]."),
               plans=plans)
    (RESULTS / "v20wrr2.json").write_text(json.dumps(out, separators=(",", ":")) + "\n",
                                          encoding="utf8")
    print(summary)


if __name__ == "__main__":
    run()
