"""Exact laboratory and share checks for a two-loop theta obstruction.

No catalogue is read.  The two-forest calculation and the tree-path elimination
use different presentations of the same block.  All row operations are integral.
"""
import argparse
from itertools import combinations, product
from math import gcd
from pathlib import Path

from common import RESULTS, save_result


LEGS = "pcaiqd"
ENERGY = dict(zip(LEGS, (1, 0, 0, 0, 1, 0)))
SHARE = dict(zip(LEGS[2:], (0, 0, 2, 1)))
BLOCK = (("U", "I", 2), ("U", "A", 2), ("U", "B", 2),
         ("I", "L", 1), ("A", "V", 1), ("B", "V", 1), ("L", "V", 0))
PORTS = dict(zip(LEGS, "ABAIAB"))
BRIDGES = (("apq", 1), ("pq", 3), ("cd", 1),
           ("pcqd", 1), ("pc", 2), ("qd", 2), ("ai", 0))
CLUSTER = set("pcqd")
ROOT = "L"


def unit(n, i):
    return tuple(int(j == i) for j in range(n))


def plus(*rows):
    return tuple(map(sum, zip(*rows)))


def minus(a, b):
    return tuple(x - y for x, y in zip(a, b))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def clean(v):
    f = gcd(*v)
    if not f:
        return v
    if next(x for x in v if x) < 0:
        f = -f
    return tuple(x // f for x in v)


def echelon(rows, stop=None):
    """Partial elimination returns a basis and dependencies on remaining columns."""
    basis = {}
    residual = []
    for row in rows:
        r = clean(row)
        for p, v in basis.items():
            if r[p]:
                r = clean(tuple(v[p] * x - r[p] * y for x, y in zip(r, v)))
        if not any(r):
            continue
        j = next(k for k, x in enumerate(r) if x)
        if stop is not None and j >= stop:
            residual.append(r[stop:])
        else:
            basis[j] = r
    return basis, residual


def rank(rows):
    return len(echelon(rows)[0])


def projection(rows, n):
    internal, constraints = echelon(rows, n)
    return len(internal), list(echelon(constraints)[0].values())


def pair(i, j):
    return "".join(sorted((i, j)))


def allpairs(legs):
    return [pair(i, j) for i, j in combinations(legs, 2)]


def tree_components(edges, indices, vertices):
    """The list of connected components, or None if a cycle is present."""
    part = {v: frozenset([v]) for v in vertices}
    for e in indices:
        u, v = edges[e][:2]
        if part[u] == part[v]:
            return None
        both = part[u] | part[v]
        for w in both:
            part[w] = both
    return set(part.values())


def block_terms(edges, root, ports):
    """All maximizing U terms and all relevant two-forest complements."""
    size = len(edges)
    vertices = {u for edge in edges for u in edge[:2]}
    assert len(vertices) + 1 == size and root in vertices
    d = [w for u, v, w in edges]
    all_edges = set(range(size))
    trees, terms = [], []
    for order in (2, 3):
        for cut in combinations(range(size), order):
            parts = tree_components(edges, all_edges.difference(cut), vertices)
            if not parts:
                continue
            row = tuple(int(k in cut) for k in range(size))
            if order == 2:
                trees.append(row)
            else:
                away, = (s for s in parts if root not in s)
                mask = "".join(i for i, v in ports.items() if v in away)
                if len(mask) >= 2:
                    terms.append((row, mask))
    top = max(dot(row, d) for row in trees)
    win = [row for row in trees if dot(row, d) == top]
    return top, win, [(minus(row, win[0]), mask) for row, mask in terms]


def edge_path(edges, tree, start, end):
    if start == end:
        return []
    adj = {}
    for e in tree:
        u, v = edges[e][:2]
        adj.setdefault(u, []).append((v, e))
        adj.setdefault(v, []).append((u, e))
    todo = [(start, [])]
    seen = {start}
    while todo:
        v, p = todo.pop()
        for u, e in adj.get(v, []):
            if u == end:
                return p + [e]
            if u not in seen:
                seen.add(u)
                todo.append((u, p + [e]))
    raise AssertionError("disconnected tree")


def exchanges(edges, tree):
    """Basic optimal-tree swaps for minimum scalar edge costs."""
    for e, (u, v, cost) in enumerate(edges):
        if e in tree or u == v:
            continue
        for q in edge_path(edges, tree, u, v):
            assert edges[q][2] <= cost
            if edges[q][2] == cost:
                yield e, q


def tree_min(edges):
    vertices = {u for edge in edges for u in edge[:2]}
    tree = []
    for e in sorted(range(len(edges)), key=lambda k: edges[k][2]):
        if tree_components(edges, tree + [e], vertices):
            tree.append(e)
    assert len(tree) == len(vertices) - 1
    return tree


def paths_away(edges, root, left, right):
    def more(seq, used):
        v = seq[-1]
        if v == right:
            yield seq, used
            return
        for e, (a, b, cost) in enumerate(edges):
            if v not in (a, b):
                continue
            u = a if b == v else b
            if u != root and u not in seq:
                yield from more(seq + [u], used + [e])

    if root not in (left, right):
        yield from more([left], [])


def path_lift(edges, root, ports, caps):
    """Project a fixed active pattern, using at most three common unknowns.

    The routine assumes a theta block without an edge below its local cost
    to the root. caps is a dictionary on distinct *real* label pairs.
    """
    m = len(edges)
    tree = tree_min(edges)
    chords = sorted(set(range(m)).difference(tree))
    assert len(chords) == 2
    vertices = {v for edge in edges for v in edge[:2]}
    above = {v: edge_path(edges, tree, v, root)[0] for v in vertices - {root}}
    d = [cost for u, v, cost in edges]
    assert all(all(d[above[v]] <= e[2] for v in e[:2] if v != root) for e in edges)
    pairs = sorted(caps)
    # Only the two chord costs and, when used, the composite price are retained.
    swaps = set(exchanges(edges, tree))
    active = []
    middle = set()
    raw = []
    width = m + len(pairs)
    for index, key in enumerate(pairs):
        x, y = (ports[i] for i in key)
        for vs, path in paths_away(edges, root, x, y):
            cost = sum(d[above[v]] for v in vs) - sum(d[e] for e in path)
            assert cost <= caps[key]
            if cost < caps[key]:
                continue
            # The root and the whole labelled path are grounded for the off-path forest.
            def ground(v):
                return root if v in vs else v
            contracted = [(ground(a), ground(b), c) for a, b, c in edges]
            off = [e for v, e in above.items() if v not in vs]
            swaps.update(exchanges(contracted, off))
            parts = [[]]
            jumps = []
            for j, v in enumerate(vs):
                parts[-1].append(v)
                if j < len(path) and path[j] in chords:
                    jumps.append(chords.index(path[j]))
                    parts.append([])
            valleys = []
            for part in parts:
                # In each T-segment exactly its top vertex has its parent outside.
                up, = [above[v] for v in part
                       if not set(edges[above[v]][:2]).issubset(part)]
                valleys.append(up)
            if len(jumps) == 2:
                middle.add(valleys[1])
            active.append((index, tuple(valleys), tuple(jumps)))
            lhs = plus(*(unit(width, j) for j in valleys))
            rhs = plus(unit(width, m + index), *(unit(width, chords[j]) for j in jumps))
            raw.append(minus(lhs, rhs))
    swap_rows = [minus(unit(width, i), unit(width, j)) for i, j in sorted(swaps)]
    raw.extend(swap_rows)
    assert len(middle) <= 2 and len({d[j] for j in middle}) <= 1

    # Reorder columns to eliminate the signed graph before the shared costs.
    ncost = 2 + bool(middle)
    order = tree + chords
    dim = len(tree) + ncost + len(pairs)
    a = [unit(dim, order.index(i)) for i in range(m)]
    prices = [unit(dim, len(tree) + j) for j in range(ncost)]
    rows = [minus(a[i], a[j]) for i, j in sorted(swaps)]
    for index, vv, jj in active:
        value = unit(dim, len(tree) + ncost + index)
        if not jj:
            rows.append(minus(a[vv[0]], value))
        else:
            price = prices[2 if len(jj) == 2 else jj[0]]
            rows.append(minus(plus(a[vv[0]], a[vv[-1]]), plus(value, price)))
    for j in sorted(middle):
        rows.append(minus(plus(a[j], prices[2]), plus(prices[0], prices[1])))
    first, residual = echelon(rows, len(tree))
    last, out = projection(residual, ncost)
    internal_rank = len(first) + last - int(bool(middle))
    direct_rank, direct_out = projection(raw, m)
    assert direct_rank == internal_rank and len(out) == len(direct_out) == rank(out + direct_out)
    info = dict(tree=tree, chords=chords, active_paths=len(active),
                swaps=[list(z) for z in sorted(swaps)], middle_tree_edges=sorted(middle),
                shared_columns=ncost, shared_rank=last, internal_rank=internal_rank,
                pair_order=pairs, projected_rank=len(out), projected_rows=out)
    return info, raw


def support(full):
    top, win, terms = block_terms(BLOCK, ROOT, PORTS)
    bridges = BRIDGES + ((LEGS, 0),) * int(full)
    d = tuple(e[2] for e in BLOCK) + tuple(v for _, v in bridges)
    pad = lambda x: x + (0,) * len(bridges)
    rows = [pad(minus(term, win[0])) for term in win[1:]]
    h = {q: [] for q in allpairs(LEGS)}
    for term, mask in terms:
        for q in allpairs(mask):
            h[q].append(pad(term))
    for j, (mask, val) in enumerate(bridges):
        for q in allpairs(mask):
            h[q].append(unit(len(d), len(BLOCK) + j))
    height = {q: max(dot(x, d) for x in seq) for q, seq in h.items()}
    keep = {q: [x for x in seq if dot(x, d) == height[q]] for q, seq in h.items()}
    return top, d, rows, height, keep


def laboratory(full):
    top, d, common, h, keep = support(full)
    n = len(d)
    point = d + tuple(ENERGY.values()) + (1,)
    dim = len(point)
    pad = lambda x: x + (0,) * (dim - n)
    energy = {i: unit(dim, n + j) for j, i in enumerate(LEGS)}
    data, forms = [], []
    for key, vv in keep.items():
        i, j = key
        for term in vv:
            row = minus(pad(term), plus(energy[i], energy[j]))
            data.append((i, j, -dot(point, row)))
            forms.append(row)
    for v in LEGS[1:]:
        data.append((LEGS[0], v, ENERGY[v]))
        forms.append(minus((0,) * dim, energy[v]))
    # The virtual angular edge is free, so its ties impose w = lambda_pc.
    data.append((LEGS[0], LEGS[1], -1))
    forms.append(unit(dim, dim - 1))
    tree = tree_min(data)
    exchange = list(exchanges(data, tree))
    rows = [pad(x) for x in common] + [energy[i] for i in LEGS if not ENERGY[i]]
    rows.extend(minus(forms[i], forms[j]) for i, j in exchange)
    assert all(dot(r, point) == 0 for r in rows)
    unmarked = tree_min(data[:-1])
    height = -sum(data[j][2] for j in unmarked)
    for i, j in combinations(LEGS, 2):
        path = edge_path(data, unmarked, i, j)
        assert -max(data[e][2] for e in path) == int({i, j} <= CLUSTER)
    w = 1
    D = height - w
    S = 2 * sum(ENERGY[i] for i in LEGS[2:]) + D
    k = rank(rows)
    assert k == dim - 1
    return dict(dim=dim, rank=k, maximum_tree_height=height, D=D, S=S,
                m=1 + (2 * (ENERGY["p"] + ENERGY["c"]) + S + top) // w,
                angular_exchange_rows=len(exchange), direction=point)


def forests(legs):
    for targets in product(legs, repeat=len(legs)):
        parent = dict(zip(legs, targets))
        roots = {}
        for i in legs:
            seen = set()
            j = i
            while parent[j] != j and j not in seen:
                seen.add(j)
                j = parent[j]
            if j in seen:
                break
            roots[i] = j
        else:
            yield [(i, j) for i, j in parent.items() if i != j], roots


def shares(full):
    top, d, common, h, keep = support(full)
    legs = LEGS[2:]
    point = d + tuple(SHARE[i] for i in legs)
    dim = len(point)
    zero = (0,) * dim
    pad = lambda x: x + (0,) * len(legs)
    c = {i: unit(dim, j + len(d)) for j, i in enumerate(legs)}
    g = {q: pad(v[0]) for q, v in keep.items()}
    T = {"D": [], "W": []}
    for p in LEGS[:2]:
        T[p] = [(zero, ())]
        for j in legs:
            key = pair(p, j)
            T[p].append((minus(g[key], c[j]), (key,)))
    for arcs, root in forests(legs):
        f = plus(zero, *(minus(g[pair(i, j)], c[j]) for i, j in arcs))
        use = tuple(pair(i, j) for i, j in arcs)
        T["D"].append((f, use))
        direct = pair(*LEGS[:2])
        T["W"].append((plus(f, g[direct]), use + (direct,)))
        for i in legs:
            x, y = pair("c", i), pair("p", root[i])
            T["W"].append((minus(plus(f, g[x], g[y]), c[i]), use + (x, y)))
    assert len(T["D"]) == 125
    # All four c's are variables. One of the zero equations fixes the scale.
    rows = [pad(v) for v in common] + [c[i] for i in legs if SHARE[i] == 0]
    values, counts, used = {}, {}, set()
    for k, terms in T.items():
        maximum = max(dot(x, point) for x, _ in terms)
        active = [(x, s) for x, s in terms if dot(x, point) == maximum]
        values[k], counts[k] = maximum, len(active)
        rows.extend(minus(v, active[0][0]) for v, s in active[1:])
        for v, s in active:
            used.update(s)
    for key in sorted(used):
        rows.extend(pad(minus(row, keep[key][0])) for row in keep[key][1:])
    assert all(dot(r, point) == 0 for r in rows)
    w = values["W"] - values["D"] - values["p"] - values["c"]
    S = sum(SHARE.values()) + values["D"]
    rk = rank(rows)
    assert w == 1 and rk == dim - 1
    return dict(dim=dim, rank=rk, orders=values, counts_before_parallel_terms=counts,
                used_pairs=sorted(used), w=w, S=S, direction=point,
                m=1 + (2 * (values["p"] + values["c"]) + S + top) // w)


def external():
    # No artificial ties between the zero and positive heights are included.
    n = len(LEGS) + 2
    E = {leg: unit(n, j) for j, leg in enumerate(LEGS)}
    point = tuple(ENERGY.values()) + (0, 1)
    theta, caps = {}, {}
    rows = [E[i] for i in LEGS if not ENERGY[i]]
    for i, j in combinations(LEGS, 2):
        q = pair(i, j)
        ht = unit(n, len(LEGS) + int({i, j} <= CLUSTER))
        theta[q] = plus(E[i], E[j], ht)
        caps[q] = dot(theta[q], point)
        if i == "p" and dot(plus(E[j], ht), point) == 0:
            rows.append(plus(E[j], ht))
    for m in combinations(LEGS, 3):
        ps = allpairs(m)
        best = min(caps[q] for q in ps)
        tied = [theta[q] for q in ps if caps[q] == best]
        rows.extend(minus(v, tied[0]) for v in tied[1:])
    first = rank(rows)
    info, path_rows = path_lift(BLOCK, ROOT, PORTS, caps)
    top, win, terms = block_terms(BLOCK, ROOT, PORTS)
    m = len(BLOCK)
    keys = info["pair_order"]
    d = tuple(v for i, j, v in BLOCK)
    exact = [minus(x, win[0]) + (0,) * len(keys) for x in win[1:]]
    for row, mask in terms:
        for key in allpairs(mask):
            assert dot(row, d) <= caps[key]
            if dot(row, d) == caps[key]:
                exact.append(row + tuple(-int(k == key) for k in keys))
    assert rank(exact) == rank(path_rows) == rank(exact + path_rows)
    for r in info["projected_rows"]:
        rows.append(tuple(sum(c * theta[key][j] for key, c in zip(keys, r))
                          for j in range(n)))
    assert all(dot(r, point) == 0 for r in rows)
    last = rank(rows)
    assert (first, last, n) == (6, 7, 8)
    return dict(dim=n, triple_rank=first, supplemented_rank=last,
                theta=caps, projected=info, full_forest_rank=rank(exact))


def middle_test():
    # This abstract test places a label even at each degree-three junction.
    # Give every pair its exact block height; the test needs no external tree.
    weights = (2, 1, 1, 0, 1, 1, 1)
    edges = [(a, b, x) for (a, b, _), x in zip(BLOCK, weights)]
    labels = {v: v for v in "UVIAB"}
    _, win, terms = block_terms(edges, ROOT, labels)
    caps = {q: max(dot(col, weights) for col, mask in terms if set(q) <= set(mask))
            for q in allpairs(labels)}
    info, raw = path_lift(edges, ROOT, labels, caps)
    assert len(info["middle_tree_edges"]) == 2
    keys = info["pair_order"]
    exact = [minus(x, win[0]) + (0,) * len(keys) for x in win[1:]]
    for row, mask in terms:
        for key in allpairs(mask):
            if dot(row, weights) == caps[key]:
                exact.append(row + tuple(-int(k == key) for k in keys))
    assert rank(exact) == rank(raw) == rank(exact + raw)
    return dict(weights=weights, chords=info["chords"], middle=info["middle_tree_edges"],
                forest_rank=rank(exact), shared_columns=info["shared_columns"])


def compute():
    ext = external()
    report = dict(labels=LEGS, energies=ENERGY, shares=SHARE, edges=BLOCK,
                  ports=PORTS, bridges=BRIDGES, external=ext, middle_test=middle_test())
    for flag in (False, True):
        lab, f = laboratory(flag), shares(flag)
        top, d, common, heights, keep = support(flag)
        assert lab["S"] == f["S"] == 4 and lab["m"] == f["m"] == 11
        assert f["orders"] == {"D": 1, "W": 3, "p": 1, "c": 0}
        assert min(ext["theta"].values()) == 0
        assert all(h <= ext["theta"][q] for q, h in heights.items())
        report["with_full" if flag else "original"] = dict(
            laboratory=lab, share=f, heights=heights, U=top)
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    cfg = parser.parse_args()
    result = compute()
    save_result("theta_lift.json", result, cfg.out)
    for name in ("original", "with_full"):
        print(name, [(k, result[name][k]["dim"], result[name][k]["rank"])
                     for k in ("laboratory", "share")])
