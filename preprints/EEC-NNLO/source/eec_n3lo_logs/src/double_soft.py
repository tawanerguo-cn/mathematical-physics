"""Labelled order-six double-soft candidates. Exact forest and active-rank checks."""

import argparse
from functools import lru_cache
from itertools import combinations, product
from math import gcd
from pathlib import Path

from common import RESULTS, digest, save_result
from nested import determinant


ORIGINAL = "LF RG LN NH RJ GV VW GX XZ FW FZ HP HQ NS SV SX PJ QJ".split()
SWAP = {"HQ": "NQ", "NS": "HS"}
MARK = ["PW", "QZ"]
VERTICES = set("".join(ORIGINAL))
QUARK = "LNHPJRGVWFL"


def connected(vertices, edges, root):
    found = {root}
    while True:
        old = len(found)
        for edge in edges:
            if found.intersection(edge) and set(edge) <= vertices:
                found.update(edge)
        if old == len(found):
            return found


def colours(d):
    left, right = set("LPQ"), set("RWZ")
    free = sorted(VERTICES - left - right)
    accepted = []
    counts = [0, 0, 0]
    for bits in product([0, 1], repeat=len(free)):
        counts[0] += 1
        plus = left | {x for x, bit in zip(free, bits) if bit}
        sides = [(plus, "L"), (VERTICES - plus, "R")]
        if any(connected(side, d, root) != side for side, root in sides):
            continue
        counts[1] += 1
        if any(
            not set(edge).intersection(side) <= connected(side, [e for e in d if d[e] <= d[edge]], root)
            for edge in d
            if len(set(edge) & plus) == 1
            for side, root in sides
        ):
            continue
        counts[2] += 1
        accepted.append("".join(sorted(plus)))
    assert set(accepted) == {"FHLNPQ", "FHLNPQS"}
    return {
        "all": counts[0],
        "connected": counts[1],
        "path_test": counts[2],
        "left_sets": sorted(accepted),
    }


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def independent(rows):
    pivots, selected = {}, []
    for row in sorted(rows):
        v = list(row)
        for j, x in enumerate(v):
            if not x:
                continue
            if j not in pivots:
                g = gcd(*v)
                pivots[j] = [a // g for a in v]
                selected.append(list(row))
                break
            p = pivots[j]
            v[:] = [a * p[j] - x * b for a, b in zip(v, p)]
    return selected


def analyse(d, s_left, hard=None):
    """Evaluate one endpoint, choosing a zero-order r as anchor and w=1."""
    plus = set("FHLNPQ" + ("S" if s_left else ""))
    cut = (
        ["FW", "FZ", "SV", "SX", "PJ", "QJ"]
        if s_left
        else ["FW", "FZ", "NS" if "NS" in d else "HS", "PJ", "QJ"]
    )
    assert set(cut) == {e for e in d if len(set(e) & plus) == 1}
    uncut = [e for e in d if e not in cut]
    alternative = hard is not None
    extra = {None: (), 1: ("FW", "PJ"), 2: ("FZ", "QJ")}[hard]
    anchor = "FZ" if hard == 1 else "FW"
    c = {e: int(e not in ("FW", "FZ")) + int(e in extra) for e in cut}
    free = [e for e in cut if e != anchor]
    names = ["w"] + ["d_" + e for e in uncut] + ["c_" + e for e in free]
    ray = [1] + [d[e] for e in uncut] + [c[e] for e in free]
    n = len(ray)
    assert n == 18
    # A nonzero positive expression is (growth, one leading exponent,
    # spanning set of differences between active exponents). None means zero.
    one = (0, (0,) * n, frozenset())

    def var(name, sign=1):
        i = names.index(name)
        return sign * ray[i], tuple(sign * int(i == j) for j in range(n)), frozenset()

    def mul(*args):
        if None in args:
            return None
        if not args:
            return one
        return (
            sum(a[0] for a in args),
            tuple(map(sum, zip(*(a[1] for a in args)))),
            frozenset().union(*(a[2] for a in args)),
        )

    def add(*args):
        terms = [a for a in args if a is not None]
        if not terms:
            return None
        h = max(a[0] for a in terms)
        top = [a for a in terms if a[0] == h]
        v = top[0][1]
        rows = set().union(*(a[2] for a in top))
        rows.update(sub(a[1], v) for a in top if a[1] != v)
        return h, v, frozenset(rows)

    def inv(a):
        # Only for denominators whose differences are separately retained.
        return -a[0], tuple(-x for x in a[1]), frozenset()

    def height(a):
        return None if a is None else a[0]

    z = var("w", -1)
    alpha = {e: var("d_" + e) for e in uncut}
    r = {e: one if e == anchor else var("c_" + e, -1) for e in cut}
    total = add(*r.values())
    f = {e: mul(a, inv(total)) for e, a in r.items()}
    green = {}
    U = one
    for side, root in [(plus, "L"), (VERTICES - plus, "R")]:
        edges = [e for e in uncut if set(e) <= side]

        def complement(forest):
            return mul(*(alpha[e] for e in edges if e not in forest))

        tree = add(
            *(
                complement(t)
                for t in combinations(edges, len(side) - 1)
                if connected(side, t, root) == side
            )
        )
        U = mul(U, tree)
        for forest in combinations(edges, len(side) - 2):
            other = side - connected(side, forest, root)
            if not other or connected(other, forest, min(other)) != other:
                continue
            term = mul(complement(forest), inv(tree))
            for i, j in product(sorted(other), repeat=2):
                green[i, j] = add(green.get((i, j)), term)

    def pair(a, b):
        return add(*(green.get((i, j)) for i in a for j in b))

    G = {(a, b): pair(a, b) for a in cut for b in cut}
    L = {a: add(one, *(mul(G[a, b], f[b]) for b in cut)) for a in cut}
    V = [{a: pair(m, a) for a in cut} for m in MARK]
    T = [add(one, *(mul(v[a], f[a]) for a in cut)) for v in V]
    Y = pair(*MARK)
    g = {v: height(add(one, *(mul(pair(v, e), f[e]) for e in cut))) for v in sorted(VERTICES)}
    assert all(height(L[e]) == max(g[x] for x in e) == d[e] - c[e] for e in cut)
    tau = list(map(height, T))
    assert tau == [max(g[x] for x in m) for m in MARK] == [int(hard != i) for i in [1, 2]]

    def subsets(S, first=False):
        for size in range(1, len(S) + 1):
            for part in combinations(S, size):
                if not first or part[0] == S[0]:
                    yield part, tuple(a for a in S if a not in part)

    @lru_cache(None)
    def tree_at(S, j):
        if len(S) == 1:
            return one
        rest = tuple(a for a in S if a != j)
        return add(
            *(
                mul(tree_at(B, k), G[k, j], f[j], tree_at(tuple(a for a in S if a not in B), j))
                for B, _ in subsets(rest, True)
                for k in B
            )
        )

    @lru_cache(None)
    def forest_on(S):
        if not S:
            return one
        return add(
            *(mul(forest_on(rest), add(*(tree_at(B, j) for j in B))) for B, rest in subsets(S, True))
        )

    Df = forest_on(tuple(cut))
    mixed = add(
        *(
            mul(
                forest_on(rest),
                add(*(mul(f[i], V[0][i]) for i in B)),
                add(*(mul(tree_at(B, j), V[1][j]) for j in B)),
            )
            for B, rest in subsets(tuple(cut))
        )
    )
    numerator = add(mul(Df, Y), mixed)
    base = mul(Df, *T)
    angular = add(base, mul(z, numerator))
    rho = height(numerator) - height(base)
    Z = height(numerator) - height(Df)
    assert rho == 1 and Z == 3 - int(alternative)
    assert (height(U), height(Df), height(Y)) == ((0, 2, 1) if s_left else (2, 1, 1))
    m = 1 + sum(c.values()) + height(U) + height(Df) + 2 * sum(tau)
    n0 = -sum(d[e] for e in uncut) + 2 * height(U) + sum(c.values()) + height(Df) + 3 * sum(tau)
    assert m == 11 and n0 == -1 - int(alternative)
    polys = [total, U, Df, *T, angular]
    raw = set().union(*(a[2] for a in polys))
    extended = raw.union(*(a[2] for a in L.values()))
    assert all(sum(x * y for x, y in zip(row, ray)) == 0 for row in extended)
    raw_rank = len(independent(raw))
    rank = len(independent(extended))
    rows = independent(extended if alternative else raw)
    minor = determinant([row[1:] for row in rows]) if rank == n - 1 else None
    if alternative:
        branch = "HP" if hard == 1 else ("HQ" if "HQ" in d else "NQ")
        i, j = names.index("d_" + branch), names.index("c_" + extra[1])
        assert all(row[i] + row[j] == 0 for row in extended)
        assert rank == 15 and raw_rank == (14 if s_left else 15)
    else:
        assert raw_rank == rank == n - 1 and minor
    tree_at.cache_clear()
    forest_on.cache_clear()
    return {
        "cut": cut,
        "c": c,
        "g": g,
        "G": [[height(G[a, b]) for b in cut] for a in cut],
        "V": [[height(v[a]) for a in cut] for v in V],
        "Y12": height(Y),
        "T": tau,
        "U": height(U),
        "Df": height(Df),
        "Z": Z,
        "rho": rho,
        "m": m,
        "n0": n0,
        "coordinates": names,
        "ray": ray,
        "rank_without_L": raw_rank,
        "rank": rank,
        "basis_includes_L": alternative,
        "row_count": len(extended),
        "row_hash": digest(sorted(extended)),
        "basis": rows,
        "minor_without_w": minor,
    }


def graph(swapped):
    edges = [SWAP.get(e, e) if swapped else e for e in ORIGINAL]
    d = dict(zip(edges, [0] * 2 + [1] * 9 + [2] * 7))
    assert len(d) - (len(VERTICES) - 2) == 6
    assert all(sum(v in e for e in edges + MARK) == (2 if v in "LR" else 3) for v in VERTICES)
    assert QUARK[0] == QUARK[-1] and len(set(QUARK)) == len(QUARK) - 1
    assert all(x + y in edges or y + x in edges for x, y in zip(QUARK, QUARK[1:]))
    return {
        "k": 6,
        "marked": MARK,
        "d": d,
        "quark_cycle": QUARK,
        "colour_test": colours(d),
        "double_soft": {s: analyse(d, s == "L") for s in "LR"},
        "first_soft": {s: analyse(d, s == "L", 2) for s in "LR"},
        "second_soft": {s: analyse(d, s == "L", 1) for s in "LR"},
    }


def compute():
    original, swapped = graph(False), graph(True)
    for family in ["double_soft", "first_soft", "second_soft"]:
        for s in "LR":
            a, b = original[family][s], swapped[family][s]
            assert all(
                a[k] == b[k] for k in ["g", "G", "V", "Y12", "T", "U", "Df", "Z", "rho", "m", "n0"]
            )
    return {"original": original, "swapped": swapped}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    args = parser.parse_args()
    result = compute()
    save_result("double_soft.json", result, args.out)
    print("double_soft.json", digest(result))
