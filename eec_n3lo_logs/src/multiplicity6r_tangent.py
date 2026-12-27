"""Section 83b. Test all projected two-label tangent directions for the two-ring sector."""
import argparse
from collections import Counter
from functools import lru_cache
from itertools import combinations
from math import gcd
from pathlib import Path

from common import RESULTS, digest, read_result, save_result
from multiplicity6r import EXPECTED, SOURCE, FORESTS, ID, MASK, active, collect, forest, rank_change, support, vertices

NEG = tuple(tuple(-int(i == j) for i in range(4)) for j in range(4))
ZERO = (0, 0, 0, 0)


def slopes(shape, ray, dd):
    """Positive one-sided derivatives of the winning tree and two-forest terms."""
    d, diff = (*ray[4:], 0), (*dd, 0)
    top, h, masks = vertices(shape, d, True)
    du = []
    for k, (start, g) in enumerate(support(*shape)[1]):
        du.append(max(diff[j] for j in range(start, start + len(g) + 1) if d[j] == top[k]))
    dh = [-999] * 15
    for m, indices, k in masks:
        val = sum(d[i] for i in indices) - (0 if k < 0 else top[k])
        delta = sum(diff[i] for i in indices) - (0 if k < 0 else du[k])
        for r in MASK[m]:
            if val == h[r]:
                dh[r] = max(dh[r], delta)
    assert max(map(abs, dh)) <= 9
    return h, sum(du), tuple(dh)


@lru_cache(None)
def active_terms(c, h):
    """Each term is (face bit, coefficient of dc, indices adding dh)."""
    a, b, q, v = forest(c, h)
    assert a + b == 1 and q == 1 and v == 3
    terms = [(1, NEG[i], ()) for i in range(4) if c[i] == 0]
    for p, val in enumerate((a, b)):
        flag = 2 << p
        if not val:
            terms.append((flag, ZERO, ()))
        for i in range(4):
            r = ID[p, i + 2]
            if h[r] - c[i] == val:
                terms.append((flag, NEG[i], (r,)))
    for edges, contacts in FORESTS:
        val = sum(h[r] - c[j] for r, j in edges)
        ids = tuple(r for r, j in edges)
        row = [1] * 4
        for r, j in edges:
            row[j] -= 1
        if val == q:
            terms.append((8, tuple(row), ids))
        if val + h[0] == v:
            terms.append((16, tuple(row), (*ids, 0)))
        for f, g, i in contacts:
            if val + h[f] + h[g] - c[i] == v:
                t = row.copy()
                t[i] -= 1
                terms.append((16, tuple(t), (*ids, f, g)))
    return sorted(set(terms))


def inequalities(c, h, du, dh, da):
    target = {1: 0, 2: da, 4: -da, 8: -du, 16: -du}
    rows = {}
    for bit, row, indices in active_terms(c, h):
        bound = target[bit] - sum(dh[i] for i in indices)
        earlier = rows.get(row)
        if earlier is None or bound < earlier[0]:
            rows[row] = bound, bit
        elif bound == earlier[0]:
            rows[row] = bound, earlier[1] | bit
    return tuple(sorted(rows.items()))


def det3(a, b, c):
    return (a[0] * (b[1] * c[2] - b[2] * c[1])
            + a[1] * (b[2] * c[0] - b[0] * c[2])
            + a[2] * (b[0] * c[1] - b[1] * c[0]))


@lru_cache(20000)
def inverses(normals):
    """All nonsingular triples and adjugates, shared by many right-hand sides."""
    blocks = []
    for i, j, k in combinations(range(len(normals)), 3):
        a, b, c = normals[i], normals[j], normals[k]
        det = det3(a, b, c)
        if not det:
            continue
        x, y, z = ((a[t], b[t], c[t]) for t in range(3))
        adj = []
        for u, v in ((y, z), (z, x), (x, y)):
            adj.append((u[1]*v[2]-u[2]*v[1], u[2]*v[0]-u[0]*v[2], u[0]*v[1]-u[1]*v[0]))
        blocks.append((i, j, k, det, adj))
    return blocks


@lru_cache(50000)
def solutions(items):
    """Every valid vertex has a zero coordinate among the minimal original shares."""
    result = set()
    for anchor in range(4):
        if not any(row == NEG[anchor] and bound == 0 and tag & 1 for row, (bound, tag) in items):
            continue
        rows = {}
        for row, (bound, tag) in items:
            normal = row[:anchor] + row[anchor + 1:]
            prev = rows.get(normal)
            if prev is None or bound < prev[0]:
                rows[normal] = bound, tag
            elif bound == prev[0]:
                rows[normal] = bound, prev[1] | tag
        b0, mask = rows.pop((0, 0, 0))
        if b0 < 0:
            continue
        assert b0 == 0 and mask & 1
        order = tuple(sorted(rows))
        rhs = [rows[k][0] for k in order]
        flags = tuple((*k, *rows[k]) for k in order)
        matrices = inverses(order)
        assert matrices
        for i, j, k, det, adj in matrices:
            r, s, t = rhs[i], rhs[j], rhs[k]
            x, y, z = (a*r + b*s + c*t for a, b, c in adj)
            if det < 0:
                x, y, z, det = -x, -y, -z, -det
            seen = mask
            for a, b, c, bound, bit in flags:
                value = a*x + b*y + c*z - bound*det
                if value > 0:
                    break
                if not value:
                    seen |= bit
            else:
                if seen == 31:
                    div = gcd(x, y, z, det)
                    vector = (x//div, y//div, z//div, det//div)
                    result.add(vector[:anchor] + (0,) + vector[anchor:])
    return tuple(sorted(result))



@lru_cache(50000)
def candidates(c, h, du, dh, da):
    return solutions(inequalities(c, h, du, dh, da))


def inspect(key, x, a, dd, da):
    m = key[0]
    shape = key[1:]
    c = tuple(x[:4])
    h, du, dh = slopes(shape, x, dd)
    assert forest(c, h)[:2] == (a, 1 - a)
    for vec in candidates(c, h, du, dh, da):
        den = vec[-1]
        dr = (*vec[:4], *(v*den for v in dd))
        scale = 40 * max(map(abs, dr)) + 1
        u = tuple(scale*b + e for b, e in zip(x, dr))
        tops, hu, _ = vertices(shape, (*u[4:], 0), True)
        au, bu, q, v = forest(u[:4], hu)
        assert min(u[:4]) == 0 and (au, bu) == (scale*a + den*da, scale*(1-a) - den*da)
        assert v - q - au - bu == scale
        assert sum(tops) + sum(u[:4]) + q + 2*(au + bu) == (m-1)*scale
        increase, dim = rank_change(key, u, scale, auxiliary=True, restrict=False)
        assert increase and dim >= 3, (key, x, dd, da, vec, u, increase, dim)
        yield vec, dim


def compute(base=RESULTS):
    data = read_result(SOURCE, base)
    assert digest(data) == EXPECTED
    groups, sizes = collect(data)
    del data
    assert len(groups) == 139557
    counts, dims, total, marks = Counter(), Counter(), Counter(), Counter()
    examples = {}
    for key, members in groups.items():
        if len(members) < 2:
            continue
        size, m = sizes[key], key[0]
        family = "insertions" if key[1][0] or key[2][0] else "matches"
        assert len(set(x[4:] for x in members)) == len(members)
        for x, (p, ref) in members.items():
            a = int(p == 8)
            directions = set()
            for y, (p2, ref2) in members.items():
                if y == x:
                    continue
                dy = tuple(v - u for u, v in zip(x[4:], y[4:]))
                ay = int(p2 == 8) - a
                v = (*dy, ay)
                div = gcd(*v) * (1 if next(b for b in v if b) > 0 else -1)
                unit = tuple(b // div for b in v)
                assert unit not in directions
                directions.add(unit)
                for sign in (1, -1):
                    dd = tuple(sign*z for z in dy)
                    da = sign*ay
                    result = list(inspect(key, x, a, dd, da))
                    counts[m, sign, len(result)] += size
                    marks[m, sign, a != int(p2 == 8)] += size
                    total[family, "tried"] += size
                    total[family, "valid"] += size * bool(result)
                    total[family, "vertices"] += size * len(result)
                    for vertex, dim in result:
                        dims[m, dim] += size
                    if result and (m not in examples or len(result) > len(examples[m]["vertices"])):
                        examples[m] = dict(shape=key[1:], refs=[ref, ref2], profiles=[p, p2],
                                           rays=[list(x), list(y)], sign=sign,
                                           vertices=[[list(t), dim] for t, dim in result])
    tries = sum(counts.values())
    valid = sum(v for (m, sign, n), v in counts.items() if n)
    checks = sum(dims.values())
    assert tries == 4 * 520920
    assert checks == sum(n*v for (m, sign, n), v in counts.items())
    for fun in (active, forest, active_terms, candidates, inverses, solutions, support):
        fun.cache_clear()
    return dict(
        source=SOURCE, source_digest=EXPECTED, graph_slope_orbits=len(groups),
        pairwise_distinct_lengths=True, any_three_projected_labels_independent=True,
        signed_ordered_tests=tries, nonempty=valid, vertices_checked=checks,
        rank_failures=0, augmented_fan=True, zero_lengths_released=True,
        family_columns=["family", "tests", "nonempty", "vertices"],
        by_family=[[family, *(total[family, k] for k in ("tried", "valid", "vertices"))]
                   for family in ("matches", "insertions")],
        direction_columns=["m", "sign", "same_mark", "different_marks"],
        directions=[[m, s, marks[m, s, False], marks[m, s, True]]
                    for m in range(8, 12) for s in (1, -1)],
        counts_columns=["m", "sign", "valid_vertices", "cases"],
        counts=[[*k, v] for k, v in sorted(counts.items())],
        dimension_columns=["m", "face_dimension", "rank_increased"],
        rank_checks=[[*k, v] for k, v in sorted(dims.items())],
        examples={str(m): v for m, v in sorted(examples.items())},
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS, help="both source and result directory")
    args = parser.parse_args()
    report = compute(args.out)
    save_result("multiplicity6r_tangent.json", report, args.out)
    print({k: v for k, v in report.items() if k != "examples"})
