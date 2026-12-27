"""Fermion traces in the five-particle three-loop moving graphs of section 63."""

import argparse
import json
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path

from common import RESULTS, digest, read_result, save_result
from loops3_match import raw_sides
from planar5 import SOURCE, cases


def full_graph(data, row, extra):
    """Rebuild the full graph, including the two measured cut edges."""
    (l, lv, le, lp), (r, rv, re, rp) = raw_sides(data, row, extra)
    off = len(lv)
    assert len(rv) + off == 14 and lv == set(range(off)) and rv == set(range(len(rv)))
    roots = l, r + off
    edges = [(u, v) for u, v, _ in le]
    edges.extend((u + off, v + off) for u, v, _ in re)
    edges.extend((u, v + off) for u, v in zip(lp, rp, strict=True))
    assert len(edges) == 20 and len(lp) == 5
    return roots, edges


def short_cycles(roots, edges):
    """Suppress the two current roots and count vertex sets of 2- and 3-cycles."""
    adj = [[] for _ in range(14)]
    for u, v in edges:
        assert u != v
        adj[u].append(v)
        adj[v].append(u)
    for v in range(14):
        assert len(adj[v]) == 3 - int(v in roots)
    for r in roots:
        a, b = adj[r]
        if a == b:
            assert a not in roots
            return "root_bubble"
        adj[a].remove(r)
        adj[b].remove(r)
        adj[a].append(b)
        adj[b].append(a)
        adj[r] = []
    double = set()
    triangles = set()
    for v, nb in enumerate(adj):
        if v in roots:
            assert not nb
            continue
        assert len(nb) == 3 and v not in nb
        for a, b in combinations(nb, 2):
            if a == b:
                double.add(tuple(sorted((a, v))))
            elif b in adj[a]:
                triangles.add(tuple(sorted((a, b, v))))
    assert len(double) <= 1 and len(double) + len(triangles) <= 2
    return f"{len(double)},{len(triangles)}"


def even_masks(edges):
    """A fundamental cycle basis over F_2. Parallel edges retain distinct bits."""
    tree = [[] for _ in range(14)]
    dsu = list(range(14))

    def find(v):
        while dsu[v] != v:
            v = dsu[v]
        return v

    chords = []
    for i, (u, v) in enumerate(edges):
        a, b = find(u), find(v)
        bit = 1 << i
        if a == b:
            chords.append((u, v, bit))
        else:
            dsu[a] = b
            tree[u].append((v, bit))
            tree[v].append((u, bit))
    path = [None] * 14
    path[0] = 0
    queue = [0]
    for u in queue:
        for v, b in tree[u]:
            if path[v] is None:
                path[v] = path[u] ^ b
                queue.append(v)
    assert len(queue) == 14 and len(chords) == 7
    masks = [0]
    for u, v, bit in chords:
        cycle = path[u] ^ path[v] ^ bit
        masks.extend([x ^ cycle for x in masks])
    assert len(masks) == 128
    return masks


def assignments(roots, edges):
    rootbits = sum(1 << r for r in roots)
    must = sum(1 << i for i, (u, v) in enumerate(edges) if u in roots or v in roots)
    for mask in even_masks(edges):
        if mask & must != must:
            continue
        # At max degree 3 an even subset is a disjoint union of cycles.
        # Use adjacency only for connectivity. Parallel edges remain in mask.
        active = 0
        rows = [0] * 14
        rem = mask
        while rem:
            bit = rem & -rem
            rem -= bit
            u, v = edges[bit.bit_length() - 1]
            active |= (1 << u) | (1 << v)
            rows[u] |= 1 << v
            rows[v] |= 1 << u
        assert active.bit_count() == mask.bit_count()
        channel = "SG"
        size = 0
        while active:
            queue = active & -active
            component = 0
            while queue:
                bit = queue & -queue
                queue -= bit
                component |= bit
                queue |= rows[bit.bit_length() - 1] & ~component
            active -= component
            n = (component & rootbits).bit_count()
            if component.bit_count() - n < 2 + int(n == 1):
                break
            if n == 2:
                channel = "NS"
            size += 1
        else:
            assert 1 <= size <= 3 and (channel == "NS" or size >= 2)
            yield channel, size, mask


def compute(base=RESULTS):
    data = read_result(SOURCE, base)
    short = defaultdict(Counter)
    maxima = {c: defaultdict(Counter) for c in ("NS", "SG")}
    examples = {c: {} for c in maxima}
    masks = {c: defaultdict(Counter) for c in maxima}
    for index, (row, extra, label, m) in enumerate(cases(data)):
        roots, edges = full_graph(data, row, extra)
        kind = short_cycles(roots, edges)
        assert (kind == "root_bubble") == label.startswith("root_bubble")
        short[m][kind] += 1
        best = {"NS": 0, "SG": 0}
        for ch, n, mask in assignments(roots, edges):
            masks[ch][m][n] += 1
            best[ch] = max(best[ch], n)
            if n > examples[ch].get(m, (0,))[0]:
                examples[ch][m] = (n, index, mask)
        if kind == "root_bubble":
            assert best == {"NS": 0, "SG": 0}
        for ch, n in best.items():
            maxima[ch][m][n] += 1
    for m, table in short.items():
        expected = data["fixed_label_total"][str(m)]
        assert sum(table.values()) == expected
        for ch in maxima:
            assert sum(maxima[ch][m].values()) == expected
    result = {
        "source_digest": digest(data),
        "short_cycles": short,
        "maxima": maxima,
        "examples": examples,
        "assignments": masks,
    }
    return json.loads(json.dumps(result))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=RESULTS)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    obj = compute(args.source)
    if args.out:
        save_result("flavour5.json", obj, args.out)
    print(json.dumps(obj, indent=2, sort_keys=True))
