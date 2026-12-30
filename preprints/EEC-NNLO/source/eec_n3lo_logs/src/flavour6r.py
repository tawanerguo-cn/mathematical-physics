"""Section 90. Fermion circuits on the six-real two-ring candidates of section 55."""
import argparse
from collections import Counter
from functools import lru_cache
from itertools import product
from pathlib import Path

from common import RESULTS, digest, read_result, save_result
from planar6r import EXPECTED, SOURCE
from multiplicity6r import collect as graph_orbits
from rings6 import raw_side, raw_sides


def routes(raw):
    """Enumerate internal parity solutions for all 32 even masks of cut lines."""
    _, vertices, edges, at, _ = raw
    n = vertices.bit_count()
    adj = [[] for _ in range(n)]
    for k, (a, b) in enumerate(edges):
        adj[a].append((b, k))
        adj[b].append((a, k))
    parent = [None] * n
    parent[0] = (-1, -1)
    order, tree = [0], set()
    for i in order:
        for j, k in adj[i]:
            if parent[j] is None:
                order.append(j)
                parent[j] = i, k
                tree.add(k)
    chords = sorted(set(range(len(edges))) - tree)
    assert len(order) == n and len(chords) == len(edges) - n + 1
    out = {}
    for mask in range(64):
        if mask.bit_count() % 2:
            continue
        initial = [[] for _ in range(n)]
        for j, i in enumerate(at):
            if mask >> j & 1:
                initial[i].append(n + j)
        states = []
        for choice in range(1 << len(chords)):
            links = [v.copy() for v in initial]
            internal = 0

            def take(k):
                nonlocal internal
                u, v = edges[k]
                links[u].append(v)
                links[v].append(u)
                internal |= 1 << k

            for i, k in enumerate(chords):
                if choice >> i & 1:
                    take(k)
            for i in reversed(order[1:]):
                if len(links[i]) % 2:
                    take(parent[i][1])
            assert len(links[0]) in (0, 2)
            if not links[0]:
                continue
            visited, groups = set(), []
            for i in order:
                if i not in visited and links[i]:
                    todo = [i]
                    visited.add(i)
                    ends = 0
                    for j in todo:
                        assert len(links[j]) == 2
                        for k in links[j]:
                            if k >= n:
                                ends |= 1 << (k - n)
                            elif k not in visited:
                                todo.append(k)
                                visited.add(k)
                    root = int(0 in todo)
                    assert ends.bit_count() in (0, 2)
                    groups.append((ends, root, len(todo) - root))
            states.append((tuple(sorted(groups)), internal))
        if states:
            out[mask] = states
    return out


@lru_cache(200000)
def combine(a, b):
    """Glue paths along their real endpoints. A circuit contains zero, one or two roots."""
    remaining = list(a + b)
    loops = []
    while remaining:
        ends, roots, strong = remaining.pop()
        uncut = not ends
        while ends:
            bit = ends & -ends
            for i, (v, r, t) in enumerate(remaining):
                if v & bit:
                    remaining.pop(i)
                    ends ^= v
                    roots += r
                    strong += t
                    break
            else:
                raise AssertionError((a, b))
        if strong < (3 if roots == 1 else 2):
            return ()
        loops.append((roots, strong, uncut))
    assert sum(q[0] for q in loops) == 2
    return tuple(sorted(loops, reverse=True))


def classify(left, right):
    best = [0, 0]
    cases = {}
    types = set()
    for mask in sorted(left.keys() & right.keys()):
        for (a, ia), (b, ib) in product(left[mask], right[mask]):
            loops = combine(a, b)
            if not loops:
                continue
            singlet = 2 - loops[0][0]
            if len(loops) >= 3:
                bubbles = {uncut for roots, strong, uncut in loops if roots == 0 and strong == 2}
                types.add((singlet, True in bubbles, False in bubbles))
            if len(loops) > best[singlet]:
                best[singlet] = len(loops)
                cases[singlet] = (mask, ia, ib, loops)
    return tuple(best), cases, sorted(types)


def check_example(data, name, index, sample, swapped):
    """Verify one witness from the original labelled edges, without path gluing."""
    mask, ia, ib, loops = sample
    if swapped:
        ia, ib = ib, ia
    left, right = raw_sides(data, data[name][index], mixed=name == "insertions")
    off = left[1].bit_count()
    links = [[] for _ in range(14)]

    def put(i, j):
        links[i].append(j)
        links[j].append(i)

    for side, shift, selected in ((left, 0, ia), (right, off, ib)):
        for i, (u, v) in enumerate(side[2]):
            if selected >> i & 1:
                put(shift + u, shift + v)
    for i, (u, v) in enumerate(zip(left[3], right[3])):
        if mask >> i & 1:
            put(u, off + v)
    assert len(links[0]) == len(links[off]) == 2
    assert all(len(y) in (0, 2) for y in links)
    cycles, seen, check = [], set(), []
    for j in range(14):
        if not links[j] or j in seen:
            continue
        path = [j]
        prev, v = -1, j
        while True:
            a, b = links[v]
            prev, v = v, (a if a != prev else b)
            if v == j:
                break
            assert v not in path and v not in seen
            path.append(v)
        seen.update(path)
        cycles.append(path)
        roots = int(0 in path) + int(off in path)
        check.append((roots, len(path) - roots, max(path) < off or min(path) >= off))
    assert tuple(sorted(check, reverse=True)) == loops
    return dict(source=name, index=index, internal_masks=[ia, ib], real_mask=mask,
                roots=[0, off], circuits=cycles)


def collect(data):
    @lru_cache(None)
    def side(layer, idx, kind=0, position=0):
        bridges, tags = data["levels"][layer][idx]
        circles = [tuple(data["cycles"][tag]) for tag in tags]
        arg = tuple((m, 0) for m in bridges), tuple((g, (0,) * (len(g) + 1)) for g in circles)
        return routes(raw_side(arg, (kind, position, 0) if kind else None))

    @lru_cache(None)
    def pair(a, b):
        return classify(side(*a), side(*b))

    hist, examples, flags, signatures = Counter(), {}, Counter(), {}
    for name in ("matches", "insertions"):
        for index, r in enumerate(data[name]):
            if name == "matches":
                p, k, i, j = r[:4]
                a, b = sorted([(k, i), (2 - k, j)])
                group = "two"
            else:
                pos, where, kind, mask, _, _ = r
                p, k, i, j = data["one_ring"][pos][:4]
                assert k == 0
                x = [(0, i), (1, j)]
                x[where] += (kind, mask)
                a, b = x
                group = "root" if mask == 63 else ("triangle" if kind == 3 else "bubble")
            best, cases, types = pair(a, b)
            signatures[index if name == "matches" else -1-index] = (group, r[-1], *best)
            for sig, uncut, cut in types:
                assert not cut and uncut == (group == "bubble")
                flags[group, r[-1], sig, uncut, cut] += 1
            hist[group, r[-1], *best] += 1
            for singlet, n in enumerate(best):
                if n >= 3:
                    key = group, r[-1], singlet, n
                    if key not in examples:
                        swapped = name == "matches" and a != (k, i)
                        examples[key] = check_example(data, name, index, cases[singlet], swapped)
    pair.cache_clear()
    side.cache_clear()
    combine.cache_clear()
    return hist, flags, examples, signatures


def compute(base=RESULTS):
    data = read_result(SOURCE, base)
    assert digest(data) == EXPECTED
    hist, flags, examples, signatures = collect(data)
    assert sum(hist.values()) == 316206
    assert all(a <= 3 and b <= 3 for _, _, a, b in hist)
    assert hist["root", 8, 0, 0] == 12420
    groups, sizes = graph_orbits(data)
    graphs, axes = Counter(), Counter()
    for key, members in groups.items():
        (sig,) = {signatures[ref] for _, ref in members.values()}
        assert sig[1] == key[0]
        graphs[sig] += sizes[key]
        axes[sig] += sizes[key] * len(members)
    assert axes == Counter({sig: n * 12 for sig, n in hist.items()})
    assert sum(graphs.values()) == 3340212
    rows = []
    graph_counts = []
    for group, m in sorted({(g, slope) for g, slope, _, _ in hist}):
        sub = [(a, b, n) for (g, slope, a, b), n in hist.items() if (g, slope) == (group, m)]
        total = sum(n for a, b, n in sub)
        entry = [group, m, total]
        for i in range(2):
            count = sum(n for a, b, n in sub if (a, b)[i] == 3)
            entry.extend([count, flags[group, m, i, False, False]])
        rows.append(entry)
        row = [group, m]
        for chan in (None, 0, 1):
            row.append(sum(n for (g, s, a, b), n in graphs.items()
                           if (g, s) == (group, m) and (chan is None or (a, b)[chan] == 3)))
        graph_counts.append(row)
    return dict(
        source=SOURCE, source_digest=EXPECTED,
        columns=["group", "m", "records", "ns3", "ns3_without_any_pair", "sg3", "sg3_without_any_pair"],
        counts=rows, totals=[sum(r[i] for r in rows) for i in range(2, 7)],
        graph_columns=["group", "m", "graphs", "ns3", "sg3"],
        graph_counts=graph_counts, graph_totals=[sum(r[i] for r in graph_counts) for i in range(2, 5)],
        maxima_columns=["group", "m", "max_ns", "max_sg", "records"],
        maxima=[[*k, n] for k, n in sorted(hist.items())],
        types_columns=["group", "m", "singlet", "uncut_bubble", "cut_bubble", "records"],
        three_loop_types=[[*k, n] for k, n in sorted(flags.items())],
        examples={f"{g}_{m}_{'SG' if i else 'NS'}": ex for (g, m, i, k), ex in sorted(examples.items())},
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    args = parser.parse_args()
    report = compute(args.out)
    save_result("flavour6r.json", report, args.out)
    print(report["columns"], report["counts"], report["totals"])

