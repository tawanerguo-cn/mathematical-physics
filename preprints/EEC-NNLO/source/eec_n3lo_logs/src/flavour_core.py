"""Nonplanar cubic forward cores at fixed k-B=2 and connected cuts with k0>=7."""

import argparse
import json
from collections import Counter
from itertools import combinations, permutations
from math import comb
from pathlib import Path

from common import RESULTS, digest, read_result, save_result


def cycles_graph(rings):
    return sorted(
        (min(a, b), max(a, b)) for seq in rings for a, b in zip(seq, seq[1:] + seq[:1])
    )


def sorted_edges(ee):
    return tuple(sorted((min(x, y), max(x, y)) for x, y in ee))


def templates():
    for n in range(3):
        # choose 0,1, or 2 triangles, symmetry interchanges the two off-cycle vertices
        seq = ((2, 3, 4, 5),)
        gl = [(2, 7), (4, 7), (3, 6), (5, 6), (6, 7)]
        cnt = 8
        for v in range(6, 6 + n):
            circle = (v, cnt, cnt + 1)
            cnt += 2
            others = iter(circle)
            gl = [
                (next(others) if x == v else x, next(others) if y == v else y)
                for x, y in gl
            ]
            seq += (circle,)
        yield "C4T" + str(n), cnt, seq, sorted_edges(gl)
    yield "C6", 8, ((2, 3, 4, 5, 6, 7),), ((2, 5), (3, 6), (4, 7))
    yield "C44", 10, ((2, 3, 4, 5), (6, 7, 8, 9)), ((2, 6), (3, 7), (4, 9), (5, 8))


def rawcore():
    for name, count, seq, gl0 in templates():
        for idx in range(-1, len(gl0)):
            gl = list(gl0)
            rings = seq
            v = count
            if idx >= 0:
                a, b = gl.pop(idx)
                gl.extend([(a, v), (v + 1, b)])
                rings = seq + ((v, v + 1),)
                v += 2
            gl = sorted_edges(gl)
            assert len(rings) == (v - 2) // 2 - 2
            full = [
                (j, i, x, y)
                for j, s in enumerate(rings)
                for i, (x, y) in enumerate(zip(s, s[1:] + s[:1]))
            ]
            for j, ii, x, y in full:
                if idx >= 0 and j != len(rings) - 1:
                    continue
                for k, ll, a, b in full:
                    if idx >= 0 and k != j:
                        continue
                    rest = [
                        (u, w)
                        for z, t, u, w in full
                        if (z, t) != (j, ii) and (z, t) != (k, ll)
                    ]
                    if j == k and ii == ll:
                        for r, s in ((0, 1), (1, 0)):
                            yield (
                                name,
                                "NS",
                                v,
                                sorted_edges(rest + [(x, r), (r, s), (s, y)]),
                                gl,
                            )
                    else:
                        yield (
                            name,
                            ("NS" if j == k else "SG"),
                            v,
                            sorted_edges(rest + [(x, 0), (0, y), (a, 1), (1, b)]),
                            gl,
                        )


def canonical(v, q, g):
    adj = [[] for _ in range(v)]
    for i, edges in enumerate((q, g)):
        for x, y in edges:
            adj[x].append((i, y))
            adj[y].append((i, x))
    assert len(set(q + g)) == len(q) + len(g)
    assert all(len(nb) == 3 - int(i < 2) for i, nb in enumerate(adj))
    best = None
    pms = []

    def scan(queue, id):
        nonlocal best, pms
        if id == v:
            m = tuple(queue.index(i) for i in range(v))
            key = tuple(sorted_edges((m[x], m[y]) for x, y in es) for es in (q, g))
            if best is None or key < best:
                best = key
                pms = [m]
            elif key == best:
                pms.append(m)
            return
        new = [y for _, y in adj[queue[id]] if y not in queue]
        assert len(new) <= 2
        for ns in permutations(new):
            scan(queue + ns, id + 1)

    scan((0, 1), 0)
    return best, pms


def reach(adj, mask, root):
    seen = 1 << root
    todo = seen
    while todo:
        bit = todo & -todo
        todo -= bit
        new = adj[bit.bit_length() - 1] & mask & ~seen
        seen |= new
        todo |= new
    return seen


def cuts(row, gather):
    k, ch, _name, f, g = row
    v = 2 * k + 2
    G = len(g)
    E = f + g
    adj = [0] * v
    for u, w in E:
        adj[u] |= 1 << w
        adj[w] |= 1 << u
    allv = (1 << v) - 1
    key, maps = canonical(v, f, g)
    assert key == (f, g)
    gmasks = [tuple(g.index(tuple(sorted((m[a], m[b])))) for a, b in g) for m in maps]
    assert all(tuple(sorted(m)) == tuple(range(G)) for m in gmasks)

    def action(t, m):
        return sum(1 << j for i, j in enumerate(m) if t >> i & 1)

    needed = 7 - k
    for L in range(1, allv, 4):
        R = allv ^ L
        if reach(adj, L, 0) != L or reach(adj, R, 1) != R:
            continue
        C = sum(1 << i for i, (u, w) in enumerate(E) if (L >> u ^ L >> w) & 1)
        n = C.bit_count()
        gg = C >> len(f)
        assert n <= k + 2 and gg.bit_count() <= (3 if ch == "NS" else 4)
        gather["oriented_connected"] += 1
        if gg.bit_count() < needed:
            continue
        images = [action(L, x) for x in maps]
        stabilizer = [u for t, u in zip(images, gmasks) if t == L]
        h = gg
        while h:
            b = h.bit_count()
            if b >= needed and n + b >= 3:
                gather["unreduced"] += 1
                if L == min(images) and h == min(action(h, m) for m in stabilizer):
                    assert n + b <= 8
                    weight = len(
                        {
                            (image, action(h, mm))
                            for image, mm in zip(images, gmasks, strict=True)
                        }
                    )
                    yield k + b, n + b, L, h, C, weight
            h = (h - 1) & gg


def expand(core, left, bits):
    k, Q, G = core["kstar"], core["F"], core["G"]
    v = 2 * k + 2
    f = len(Q)
    masks = [left, ((1 << v) - 1) ^ left]
    internal = [[], []]
    inner_f = [[], []]
    ports = []
    cross_f = []
    origin = []
    bubbles = []
    bubble_edge = []
    for index, (x, y) in enumerate(Q + G):
        sx, sy = 1 - ((left >> x) & 1), 1 - ((left >> y) & 1)
        if sx == sy:
            internal[sx].append((x, y))
            inner_f[sx].append(index < f)
            continue
        if sx:
            x, y = y, x
        selected = index >= f and ((bits >> (index - f)) & 1)
        if selected:
            u, w = v, v + 1
            v += 2
            masks[0] |= 1 << u
            masks[1] |= 1 << w
            internal[0].append((x, u))
            internal[1].append((y, w))
            inner_f[0].append(False)
            inner_f[1].append(False)
            bubbles.append((len(ports), len(ports) + 1))
            bubble_edge.append(index - f)
            ports.extend([(u, w), (u, w)])
            cross_f.extend((True, True))
            origin.extend((index, index))
        else:
            ports.append((x, y))
            cross_f.append(index < f)
            origin.append(index)
    sides = tuple(
        (s, masks[s], tuple(internal[s]), tuple(e[s] for e in ports)) for s in (0, 1)
    )
    return sides, bubbles, bubble_edge, inner_f, cross_f, origin


def sides(data, row, pair=None):
    """Return two graphs.shape tuples. Optionally put the ordered measured pair first."""
    if type(row) is int:
        row = data["cuts"][row]
    rr = expand(data["cores"][row["core"]], row["left"], row["bubble_mask"])[0]
    if pair is None:
        return rr
    i, j = pair
    n = row["N"]
    assert i != j and 0 <= i < n and 0 <= j < n
    order = (i, j) + tuple(x for x in range(n) if x != i and x != j)
    return tuple((r, v, e, tuple(p[t] for t in order)) for r, v, e, p in rr)


def statistics(row, tables):
    rank = tuple(tuple(x) for x in row["block_ranks"])
    size = tuple(tuple(tuple(z) for z in x) for x in row["block_sizes"])
    h = len(row["bubbles"])
    n = row["N"]
    for b in (0, 1):
        for a in range(3 - 2 * b):
            if a + b > h:
                continue
            free = 2 - a - 2 * b
            count = comb(h, b) * comb(h - b, a) * 2**a * comb(n - 2 * h, free)
            if not count:
                continue
            key = row["k0"], n, rank, h - a - b, a, b
            tables[0][key] += count
            tables[1][(row["channel"], row["valid"], size) + key] += count


def compute():
    import networkx as nx

    from graphs import shape

    raw = Counter()
    catalog = {}
    for name, ch, v, q, g in rawcore():
        k = (v - 2) // 2
        (f, h), maps = canonical(v, q, g)
        key = (k, ch, name, f, h)
        raw[key] += 1
        catalog[key] = len(maps)
    assert len({(f, g) for k, ch, name, f, g in catalog}) == len(catalog)
    cores = []
    records = []
    counts = Counter()
    labels = Counter()
    dims = Counter()
    table = (Counter(), Counter())
    for i, z in enumerate(sorted(catalog)):
        k, ch, name, f, g = z
        full = nx.Graph(f + g)
        assert nx.is_connected(full) and not nx.check_planarity(full)[0]
        assert nx.number_of_nodes(full) == 2 * k + 2
        cc = list(nx.connected_components(nx.Graph(f)))
        profile = sorted(len(t - {0, 1}) for t in cc)
        assert len(cc) == k - 2 and (ch == "NS") == any({0, 1} <= t for t in cc)
        assert all(len(t - {0, 1}) >= 2 + (len(t & {0, 1}) != 2) for t in cc)
        core = {
            "kstar": k,
            "channel": ch,
            "family": name,
            "F": f,
            "G": g,
            "roots": [0, 1],
            "nonplanar": True,
            "profile": profile,
            "aut": catalog[z],
            "generated": raw[z],
        }
        cores.append(core)
        raw_counts = Counter()
        for order, n, left, bits, C, weight in cuts(z, raw_counts):
            ab, bubbles, ids, inner, cross, origin = expand(core, left, bits)
            assert len(bubbles) == bits.bit_count() == order - k
            assert n == C.bit_count() + len(bubbles)
            assert all(len(side[3]) == n for side in ab)
            assert sum(len(e) for _, _, e, p in ab) + n == 3 * order + 2
            assert sum(v.bit_count() for _, v, e, p in ab) == 2 * order + 2
            assert all(
                (sum(x in t for t in e) + p.count(x)) == 3 - int(x == r)
                for r, v, e, p in ab
                for x in range(2 * order + 2)
                if v >> x & 1
            )
            assert sum(len(e) - v.bit_count() + 1 for _, v, e, p in ab) == order + 2 - n
            shapes = [shape(s) for s in ab]
            valid = None not in shapes
            assert valid
            sizes = tuple(
                tuple(
                    sorted(
                        (bl[1], bl[0], len({mask for _, mask in bl[3]}))
                        for bl in sh[1]
                    )
                )
                for sh in shapes
            )
            ranks = tuple(tuple(bl[0] for bl in side) for side in sizes)
            assert sum(map(sum, ranks)) == order + 2 - n
            row = {
                "core": i,
                "channel": ch,
                "kstar": k,
                "k0": order,
                "N": n,
                "left": left,
                "cross_mask": C,
                "bubble_mask": bits,
                "bubbles": bubbles,
                "bubble_edges": ids,
                "virtual_fermion": inner,
                "real_fermion": cross,
                "real_origin": origin,
                "block_ranks": ranks,
                "block_sizes": sizes,
                "valid": valid,
                "orbit": weight,
            }
            records.append(row)
            statistics(row, table)
            dims[ch, k, order, n] += 1
            labels[ch, k, order, n] += weight
            raw_counts["orbit_sum"] += weight
        assert raw_counts["orbit_sum"] == raw_counts["unreduced"]
        counts.update(raw_counts)
    assert (
        sum(table[0].values())
        == sum(table[1].values())
        == sum(comb(row["N"], 2) for row in records)
    )

    def rows(c):
        return [list(key) + [n] for key, n in sorted(c.items())]

    obj = {
        "cores": cores,
        "cuts": records,
        "measurements": rows(table[0]),
        "details": rows(table[1]),
        "dimensions": rows(dims),
        "before_quotient": rows(labels),
        "totals": {
            "generated": sum(raw.values()),
            "cores": len(cores),
            "active": len({r["core"] for r in records}),
            "cuts": len(records),
            "pairs": sum(table[0].values()),
            **counts,
        },
    }
    return json.loads(json.dumps(obj))


def paired(stubs):
    """Direct pairings of labelled ports. A three-gluon vertex occurs three times."""
    if not stubs:
        yield ()
        return
    a = stubs[0]
    for j, b in enumerate(stubs[1:], 1):
        if a == b:
            continue
        for tail in paired(stubs[1:j] + stubs[j + 1 :]):
            yield ((a, b),) + tail


def source_insertions(seq):
    """Insert L first, then R. A second insertion can split either adjacent segment."""
    for j, a in enumerate(seq):
        if len(seq[0]) == 2 and j:
            continue
        for i in range(len(a)):
            t = a[:i] + (0,) + a[i:]
            left = seq[:j] + (t,) + seq[j + 1 :]
            for m, b in enumerate(left):
                if len(seq[0]) == 2 and m:
                    continue
                for r in range(len(b)):
                    u = b[:r] + (1,) + b[r:]
                    both = left[:m] + (u,) + left[m + 1 :]
                    yield ("NS" if j == m else "SG"), tuple(cycles_graph(both))


def audit_cores(data):
    """Independent check by pairing all nonsource gluon stubs before inserting the roots."""
    from functools import cache
    from itertools import combinations_with_replacement
    from math import factorial

    import networkx as nx

    @cache
    def test(edges):
        unrooted = nx.Graph(edges)
        return nx.is_connected(unrooted) and not nx.check_planarity(unrooted)[0]

    observed = Counter()
    by_profile = []
    for k in range(3, 8):
        for degrees in combinations_with_replacement(range(2, 7), k - 2):
            if degrees.count(2) > 1 or sum(degrees) > 2 * k or max(degrees) < 4:
                continue
            nxt = 2
            cycle = []
            for d in degrees:
                cycle.append(tuple(range(nxt, nxt + d)))
                nxt += d
            seq = tuple(cycle)
            gl_only = range(nxt, 2 * k + 2)
            stubs = tuple(range(2, nxt)) + tuple(v for v in gl_only for _ in range(3))
            rings = tuple(cycles_graph(seq))
            insert = list(source_insertions(seq))
            mult = Counter(ch for ch, _ in insert)
            assert mult["NS"] == (
                6 if degrees[0] == 2 else sum(d * (d + 1) for d in degrees)
            )
            assert mult["SG"] == (
                0 if degrees[0] == 2 else sum(d * (sum(degrees) - d) for d in degrees)
            )
            total = kept = 0
            glcounts = Counter()
            for raw in paired(stubs):
                gl = sorted_edges(raw)
                total += 1
                if test(rings + gl):
                    kept += 1
                    glcounts[gl] += 1
            for gl, multiplicity in glcounts.items():
                for ch, ferm in insert:
                    key, _ = canonical(2 * k + 2, ferm, gl)
                    observed[ch, *key] += multiplicity
            by_profile.append(
                [list(degrees), total, kept, kept * mult["NS"], kept * mult["SG"]]
            )
    checks = []
    for i, rec in enumerate(data["cores"]):
        k, ch, ds = rec["kstar"], rec["channel"], rec["profile"]
        g = 2 * k - sum(ds)
        group = factorial(g) * 6**g
        for d, p in Counter(ds).items():
            group *= factorial(p) * (2 * d) ** p
        freq = observed.pop(
            (ch, tuple(map(tuple, rec["F"])), tuple(map(tuple, rec["G"])))
        )
        assert freq * rec["aut"] == group
        checks.append([i, group, rec["aut"], freq])
    assert not observed
    return {"profiles": by_profile, "core_orbits": checks}


def audit_cuts(data):
    """Use an independent edge-coloured graph matcher and literal subsets of cut gluons."""
    from collections import defaultdict

    import networkx as nx
    from networkx.algorithms.isomorphism import GraphMatcher

    saved = defaultdict(list)
    paired_counts = Counter()
    detail = Counter()
    for row in data["cuts"]:
        saved[row["core"]].append(row)
        k, n = row["k0"], row["N"]
        rank = tuple(tuple(x) for x in row["block_ranks"])
        sizes = tuple(tuple(tuple(z) for z in x) for x in row["block_sizes"])
        ab = sides(data, row)
        assert all(len(side[3]) == n for side in ab)
        assert all(
            ab[t][3][i] == ab[t][3][j] for i, j in row["bubbles"] for t in (0, 1)
        )
        for pair in combinations(range(n), 2):
            bins = [0] * 3
            for group in row["bubbles"]:
                bins[len(set(pair) & set(group))] += 1
            key = k, n, rank, *bins
            paired_counts[key] += 1
            detail[(row["channel"], row["valid"], sizes) + key] += 1

    def rows(target):
        return json.loads(
            json.dumps([list(key) + [n] for key, n in sorted(target.items())])
        )

    assert (
        rows(paired_counts) == data["measurements"] and rows(detail) == data["details"]
    )
    checked = []
    for i, rec in enumerate(data["cores"]):
        k = rec["kstar"]
        F, G = [tuple(map(tuple, rec[q])) for q in ("F", "G")]
        graph = nx.Graph()
        graph.add_edges_from(F, fermion=True)
        graph.add_edges_from(G, fermion=False)
        graph.nodes[0]["source"] = 0
        graph.nodes[1]["source"] = 1
        morph = GraphMatcher(
            graph, graph, node_match=lambda a, b: a == b, edge_match=lambda a, b: a == b
        )
        autos = list(morph.isomorphisms_iter())
        assert rec["aut"] == len(autos)
        allrows = set()
        for row in saved[i]:
            orb = set()
            for p in autos:
                x = sum(1 << p[v] for v in graph if row["left"] >> v & 1)
                b = sum(
                    1 << G.index(tuple(sorted((p[G[e][0]], p[G[e][1]]))))
                    for e in row["bubble_edges"]
                )
                orb.add((x, b))
            assert len(orb) == row["orbit"] and not orb & allrows
            allrows.update(orb)
        # Grow connected vertex sets containing root 0 and excluding root 1.
        first = frozenset((0,))
        todo = [first]
        seen = {first}
        universe = set(graph)
        expected = set()
        nconn = 0
        while todo:
            L = todo.pop()
            for v in {w for u in L for w in graph[u]} - L - {1}:
                new = L | {v}
                if new not in seen:
                    seen.add(new)
                    todo.append(new)
            if not nx.is_connected(graph.subgraph(universe - L)):
                continue
            nconn += 1
            left = sum(1 << v for v in L)
            eligible = [j for j, (x, y) in enumerate(G) if (x in L) != (y in L)]
            ncross = nx.cut_size(graph, L)
            for h in range(max(7 - k, 3 - ncross), len(eligible) + 1):
                for picked in combinations(eligible, h):
                    expected.add((left, sum(1 << v for v in picked)))
        assert allrows == expected
        checked.append([i, nconn, len(expected), len(saved[i])])
    assert sum(q[1] for q in checked) == data["totals"]["oriented_connected"]
    return {"cut_orbits": checked, "pairs": sum(paired_counts.values())}


def audit(data):
    return {"source_digest": digest(data), **audit_cores(data), **audit_cuts(data)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    parser.add_argument(
        "--audit",
        action="store_true",
        help="Verify the stored catalogue by labelled gluon matchings and rooted graph isomorphisms.",
    )
    cli = parser.parse_args()
    if cli.audit:
        report = audit(read_result("flavour_core.json.gz", cli.out))
        save_result("flavour_core_audit.json", report, cli.out)
        print(report["profiles"])
        print(len(report["cut_orbits"]), "rooted cores;", report["pairs"], "pairs")
        raise SystemExit
    obj = compute()
    save_result("flavour_core.json.gz", obj, cli.out)
    print(obj["totals"])
    print(obj["dimensions"])
    print("measurements", len(obj["measurements"]), "details", len(obj["details"]))
