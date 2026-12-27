"""Common hard-sector bounds for the slope-eight virtual contribution (§115)."""

import argparse
from collections import Counter
from functools import cache
from itertools import combinations, permutations, product
from pathlib import Path

from common import RESULTS, digest, read_result, save_result
from loops3 import dp, solve_cuts
from m8_routes import hard_pairs

H, J, A, B = 1, 64, 4, 8
N, AB = H + J, A + B
FLAGS = {"h": H, "j": J, "a": A, "b": B, "n": N}
SOFT, MARK = 0, 127


def graph(pair, place, kind):
    """Return the ring groups, bridge labels, two current roots and all edges."""
    edges, roots, bridges, groups = [], [], [], []
    ends = {}

    def grow(tree, parent, side):
        if tree == "n":
            if place == "N":
                edges.append((parent, "n", N))
                parent = "n"
            tree = ("B", "hj", "h", "j")
        if isinstance(tree, str):
            ends[side, tree] = parent
            return
        label = sum(FLAGS[z] for z in tree[1])
        vertex = (side, label, tree[0])
        if parent is not None:
            edges.append((parent, vertex, label))
            bridges.append(label)
        else:
            roots.append(vertex)
        if tree[0] == "B":
            for child in tree[2:]:
                grow(child, vertex, side)
        else:
            assert tree[0] == "R" and not groups
            prev = vertex
            for i, child in enumerate(tree[2:]):
                nxt = (side, "R", i)
                names = child if isinstance(child, str) else child[1]
                groups.append(sum(FLAGS[z] for z in names))
                edges.append((prev, nxt, -1-i))
                prev = nxt
                grow(child, nxt, side)
            edges.append((prev, vertex, -1-len(groups)))

    for side, tree in enumerate(pair):
        grow(tree, None, side)
    paths = {"a": "a", "b": "b", "j": "nP" if place == "j" else "P",
             "h": "n" if place == "h" else ""}
    for letter, middle in paths.items():
        seq = [ends[0, letter], *middle, ends[1, letter]]
        edges.extend((i, l, FLAGS[letter]) for i, l in zip(seq, seq[1:]))
    arms = ("Zb", "ZW", "Wa", "nZ") if kind == "A" else ("Zb", "Za", "nW", "WZ")
    edges.extend((i, l, SOFT) for i, l in arms)
    edges.append(("P", "W", MARK))
    incidence = Counter(v for i, l, w in edges for v in (i, l))
    assert len(incidence) == 14 and len(edges) == 20 and len(roots) == 2
    assert all(d == 3 - (v in roots) for v, d in incidence.items())
    assert len(groups) + len(bridges) == 6 and bridges.count(N) in (1, 2)
    return tuple(groups), tuple(bridges), tuple(roots), tuple(edges)


@cache
def cones(n, support):
    """Full-dimensional cones where v wins. Record all tight inequalities."""
    axes = tuple(tuple(int(i == j) for i in range(n)) for j in range(n))
    out = []
    for v in support:
        rays = walls = axes
        for u in support:
            if u == v:
                continue
            wall = tuple(i-j for i, j in zip(u, v))
            if not any(dp(wall, r) > 0 for r in rays):
                rays = ()
                break
            rays = solve_cuts(rays, walls, wall)
            walls += (wall,)
        if rays:
            zeros = tuple(sum(1 << i for i, w in enumerate(walls) if not dp(w, r))
                          for r in rays)
            out.append((rays, v, zeros))
    assert out
    return tuple(out)


@cache
def sectors(g):
    n = 4 + len(g)
    out = []
    for small in (A, B):
        for m in range(len(g)+1):
            for order in permutations(range(3)):
                # X, J, T written as products of successive ratios.
                x, j, d = (tuple(int(k <= order[i]) for k in range(3)) for i in range(3))
                terms = set()
                for i, l in combinations(range(len(g)+1), 2):
                    label = sum(g[i:l])
                    y = tuple(int(k in (i, l)) for k in range(len(g)+1) if k != m)
                    for pair, exp in [(H+A, x), (J+A, j), (H+B, x), (J+B, j), (AB, d)]:
                        if pair & label == pair:
                            a = int(pair != AB and bool(pair & small))
                            terms.add(exp + (a,) + y)
                # Dominated terms contribute a smooth positive unit.
                sup = tuple(sorted(t for t in terms if not any(
                    u != t and all(i <= j for i, j in zip(u, t)) for u in terms)))
                for rays, v, zeros in cones(n, sup):
                    rows = []
                    for q in rays:
                        yy = q[4:4+m] + (0,) + q[4+m:]
                        rows.append((dp(x, q), dp(j, q), dp(d, q), q[3], dp(v, q), yy))
                    out.append((tuple(rows), zeros))
    return tuple(out)


def power(data, row, place):
    """Return a certified positive degree or an exceptional axis type."""
    g, bridges, roots, edges = data
    x, j, d, a, f, y = row
    assert {x, j, d, a} <= {0, 1}
    if a:
        assert not x+j+d and f in (0, 1)
        return "u" + str(f)
    if not x+j+d:
        assert f in (0, 1)
        return "Y" if f else "regular"
    assert f in (0, 1, 2)
    v, m = max(x, j), min(x, j)

    def cost(w):
        if w == N:
            return x + j
        assert w.bit_count() > 1
        return min(z for label, z in [(H, x), (J, j), (AB, d)] if label & w == label)

    def lowest(w):
        if w in (H, J):
            return v + (x if w == H else j)
        if w in (A, B):
            return v + d
        return cost(w)

    assert all(y[i] + y[l] + lowest(sum(g[i:l])) >= f
               for i, l in combinations(range(len(g)+1), 2))
    phi = {"h": x, "j": j, "N": m}[place]
    scalar = j + 3*x + d - (v+phi) - sum(map(cost, bridges)) + sum(y) - (len(g)-1)*f
    base = scalar + 2*v + j + phi + bridges.count(N)*m
    if base > 0:
        return "degree"

    def test(aligned, boost):
        # Every grade here is twice a component degree. A single frame is
        # used for *all* occurrences of the shared Gaussian fluctuation.
        def grades(w):
            if w == SOFT:
                return 2*v, 2*v + 2*d - 1
            if w == MARK:
                return 2*(v+d), 2*(v+d)-1
            if w > 0:
                return tuple(min(z for bit, z in [
                    (H, 2*x-s), (J, 2*j-s),
                    (A, s if aligned & A else -s), (B, s if aligned & B else -s)
                ] if w & bit) for s in (0, 1))
            i = -1-w
            costs = [(f-boost, f-1+boost)]
            for l, yl in enumerate(y):
                if i != l:
                    c = grades(sum(g[min(i, l):max(i, l)]))
                    costs.append(tuple(2*yl+z for z in c))
            return tuple(map(min, zip(*costs)))

        by = {}
        for i, l, w in edges:
            val = grades(w)
            for point in (i, l):
                by[point] = tuple(map(min, zip(by.get(point, val), val)))
        assert all(by[r][0] == 0 for r in roots)
        unboosted = sum(t[0] for p, t in by.items() if p not in roots)
        assert unboosted >= 2*(2*v + j + phi + bridges.count(N)*m)
        selected = {p for p, t in by.items() if p not in roots and t[1] > t[0]}
        boundary = [(i, l) for i, l, w in edges if (i in selected) != (l in selected)]
        fermions = sum(i in roots or l in roots for i, l in boundary)
        extra = max(0, len(selected) - len(boundary) + fermions)
        return 2*scalar + unboosted + extra

    z = max(test(direction, frame) for direction in ([AB] if d else [A, B])
            for frame in range(2) if frame <= f)
    if z > 0:
        return "boost"
    assert z == 0 and sum(y) == 0 and bridges.count(N) == 1
    if (x, j, d, f) == (0, 0, 1, 0):
        assert roots[0][2] == "R" and roots[1][2] == "B"
        assert len(g) <= 3 and AB in bridges
        return "T"
    assert (x, j, d, f) == (0, 1, 0, 1) and base == 0
    assert sum(g) in (A+J, B+J) and len(g) in (1, 2)
    return "J"


@cache
def possible(zeros, regular):
    """Pull all regular rays first. Count residual rays on all-unsafe faces."""
    active = [i for i, ok in enumerate(regular) if not ok]
    safe = [i for i, ok in enumerate(regular) if ok]
    for m in range(len(active), 0, -1):
        for subset in combinations(active, m):
            common = -1
            for i in subset:
                common &= zeros[i]
            if not any(common & ~zeros[i] == 0 for i in safe):
                return m
    return 0


@cache
def check_face(zeros, tags):
    assert tags.count("u0") <= 1 and tags.count("u1") <= 1
    assert tags.count("J") + tags.count("T") <= 1
    regular = tuple(t not in ("u0", "u1", "Y") for t in tags)
    no_gamma = possible(zeros, regular)
    with_gamma = 1 + tags.count("u0") + tags.count("u1")
    assert max(no_gamma, with_gamma) <= 3
    return no_gamma, with_gamma


def counts(counter):
    return [[*k, n] for k, n in sorted(counter.items())]


def compute():
    rays, by_axis, by_face, exceptional = (Counter() for _ in range(4))
    pairs = tuple(hard_pairs(False, "L"))
    assert len(set(pairs)) == len(pairs) == 603
    rings = Counter()
    seen = {}
    for pair in pairs:
        current = {}
        for place, kind in product("hjN", "AN"):
            data = graph(pair, place, kind)
            g = data[0]
            if g not in seen:
                seen[g] = sorted({r for rows, _ in sectors(g) for r in rows})
            labels = {r: power(data, r, place) for r in seen[g]}
            by_axis.update((label,) for label in labels.values())
            for r, label in labels.items():
                if label in ("T", "J"):
                    exceptional[label, len(g)+1] += 1
                    if label == "T":
                        assert pair[0][0] == "R" and pair[1][0] == "B"
                        if len(g) < 3:
                            continue
                        rhs = [child for child in pair[1][2:] if not isinstance(child, str)]
                        assert len(rhs) == 1 and rhs[0][1] in ("abh", "abj")
                        assert any(child == ("B", "ab", "a", "b") for child in rhs[0][2:])
                    else:
                        assert any(t[0] == "R" and t[1] in ("aj", "bj")
                                   for t in subtrees(pair[1]))
            reduced = {r: label if label not in ("degree", "boost") else "regular"
                       for r, label in labels.items()}
            if current:
                assert current == reduced
            current = reduced
        rings[len(g)+1, data[1].count(N)] += 1
        assert len(set(current.values()) & {"T", "J"}) <= 1
        for rows, zeros in sectors(g):
            tags = tuple(current[r] for r in rows)
            by_face[check_face(zeros, tags)] += 1
            for x, j, d, a, f, y in rows:
                b = 2*(x+j) + 6*max(x, j) + 5*d - 3*a + f
                s = max(x, j) + d - a
                assert b or not (x+j+d+a+f)
                rays[x, j, d, a, f, b, s] += 1
    return {
        "pairs": len(pairs),
        "labelled_W_tests": 6 * len(pairs),
        "ordered_group_types": len(seen),
        "rings_p_nN": counts(rings),
        "ray_incidence_x_j_d_a_f_b_s": counts(rays),
        "axes_per_graph_and_decoration": counts(by_axis),
        "exceptions_by_type_p": counts(exceptional),
        "faces_without_with_gamma": counts(by_face),
        "cones_per_pair_total": sum(by_face.values()),
        "max_y_u_gamma": max(max(key) for key in by_face),
    }


def subtrees(t):
    if not isinstance(t, str):
        yield t
        for child in t[2:]:
            yield from subtrees(child)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, default=RESULTS)
    ap.add_argument("--check", action="store_true")
    cfg = ap.parse_args()
    value = compute()
    if cfg.check:
        assert value == read_result("m8_virtual.json", cfg.out)
    else:
        save_result("m8_virtual.json", value, cfg.out)
    print(value, digest(value))
