"""Explicit K_{3,3} subdivisions for the uncontracted five-particle cut graphs in section 63."""

import argparse
import json
from collections import Counter, defaultdict
from itertools import combinations, pairwise, product
from pathlib import Path

from common import RESULTS, digest, read_result, save_result
from loops3 import SKELETONS, wires
from loops3_match import insertions, raw_sides

SOURCE = "loops3_matches.json.gz"
TARGET = "planar5.json.gz"
ALPHABET = "0123456789abcd"


def cases(data):
    """Replace the order-five theta rows by their actual order-six insertions."""
    for row in data["matches"]:
        if row[1] != "theta":
            yield row, None, row[1], row[-1]
        else:
            for e, slope in insertions(data, row):
                side, name, _ = e
                if name == "root":
                    name = "root_bubble"
                yield row, e, name + str(side), slope


def full(data, row, insertion):
    """Keep both current vertices. Append the five real edges at their own endpoints."""
    (l, lv, le, lp), (r, rv, re, rp) = raw_sides(data, row, insertion)
    base = len(lv)
    assert lv == set(range(base)) and rv == set(range(14 - base))
    assert len(lp) == len(rp) == 5
    edges = [(u, v) for u, v, _ in le]
    edges.extend((u + base, v + base) for u, v, _ in re)
    edges.extend((u, v + base) for u, v in zip(lp, rp, strict=True))
    assert len(edges) == 20 and all(u != v for u, v in edges)
    degrees = Counter(v for e in edges for v in e)
    assert all(degrees[v] == 3 - int(v in (l, base + r)) for v in range(14))
    # The final five in raw_sides order are p,c,a,b',j. The witness must
    # survive deletion of both measured edges, even for a repeated endpoint.
    return edges[:-5] + edges[-3:]


def split(chain, point):
    i = chain.index(point)
    assert 0 < i < len(chain) - 1
    return chain[: i + 1], chain[i:][::-1]


def descriptor(block):
    """A pair of opposite K4 chains, or three internally disjoint chains."""
    kind, ns, root, loc, _, _ = block
    o, edges, ports = wires(kind, ns, root)
    assert set(loc) == set(range(1, len(ports) + 1)) and o not in ports
    # In the block table the order is p,c,j,a,b'. Ignore measured ports.
    ports = [ports[k - 1] for k in sorted(set(loc[2:]))]
    paths = []
    offset = 0
    for (u, v), n in zip(SKELETONS[kind], ns, strict=True):
        seg = edges[offset : offset + n + 1]
        seq = [u] + [b for a, b in seg]
        assert seq[-1] == v and list(pairwise(seq)) == seg
        paths.append(seq)
        offset += n + 1
    assert offset == len(edges)
    marked = [s for s in paths if set(s) & set(ports)]

    def port(path):
        return next(v for v in path if v in ports)

    if kind == "K":
        for left, right in combinations(marked, 2):
            if not set(left).isdisjoint(right):
                continue
            p, q = port(left), port(right)
            u, v = left[0], left[-1]
            x, y = right[0], right[-1]
            rest = [s for s in paths if s != left and s != right]
            return (
                "K_opposite",
                edges,
                [p, q],
                [u, v, q],
                [x, y, p],
                rest + list(split(left, p)) + list(split(right, q)),
            )
        assert len(marked) == 3
        assert len(set.intersection(*({s[0], s[-1]} for s in marked))) == 1
    if kind == "P":
        counts = Counter((s[0], s[-1]) for s in marked)
        assert max(counts.values()) == 2 and len(counts) >= 2
    if kind == "T":
        assert len(marked) == 3
    # Search on the skeleton, expanding each traversed chain in its actual direction.
    adj = defaultdict(list)
    for s in paths:
        adj[s[0]].append(s)
        adj[s[-1]].append(s[::-1])

    def walks(path, last):
        if path[-1] == last:
            if set(path) & set(ports):
                yield path
        else:
            for s in adj[path[-1]]:
                if s[-1] not in path:
                    yield from walks(path + s[1:], last)

    for u, v in combinations(sorted(adj), 2):
        for pack in combinations(walks([u], v), 3):
            interior = [x for s in pack for x in s[1:-1]]
            if len(set(interior)) != len(interior):
                continue
            terms = list(map(port, pack))
            segs = [s for t, p in zip(pack, terms, strict=True) for s in split(t, p)]
            return kind + "_three", edges, terms, [u, v], terms, segs
    raise AssertionError(block)


def witness(edges, pattern):
    _, block, terms, a, b, paths = pattern
    assert block == edges[: len(block)]
    # Build an outside tree without identifying any vertices.
    adj = [[] for _ in range(14)]
    for u, v in edges[len(block) :]:
        adj[u].append(v)
        adj[v].append(u)
    assert all(len(adj[t]) == 1 for t in terms)
    queue = [terms[0]]
    branch = {terms[0]: queue[:]}
    for u in queue:
        for v in adj[u]:
            if v not in branch:
                queue.append(v)
                branch[v] = branch[u] + [v]
    x = branch[terms[1]]
    if len(terms) == 2:
        all_paths = paths + [x]
    else:
        y = branch[terms[2]]
        common = 0
        while x[common] == y[common]:
            common += 1
        m = common - 1
        assert m > 0 and x[m] not in {v for e in block for v in e}
        a = a + [x[m]]
        all_paths = paths + [x[: m + 1], x[m:], y[m:]]
    lookup = {}
    for path in all_paths:
        if path[0] not in a:
            path = path[::-1]
        lookup[path[0], path[-1]] = path
    return ".".join(
        "".join(ALPHABET[i] for i in lookup[pair]) for pair in product(a, b)
    )


def check(edges, record):
    """Read only actual edges and the certificate. No block structure is required."""
    paths = [[int(c, 16) for c in q] for q in record.split(".")]
    assert len(paths) == 9 and all(len(q) >= 2 for q in paths)
    a = [paths[i][0] for i in (0, 3, 6)]
    b = [q[-1] for q in paths[:3]]
    used = set(a + b)
    assert len(used) == 6
    graph = set(edges) | {(v, u) for u, v in edges}
    for (u, v), path in zip(product(a, b), paths, strict=True):
        assert path[0] == u and path[-1] == v
        assert all(e in graph for e in pairwise(path))
        for h in path[1:-1]:
            assert h not in used
            used.add(h)
    return len(used)


def compute(base=RESULTS, saved=None):
    data = read_result(SOURCE, base)
    refs = data["blocks"]
    patterns = [descriptor(row) for row in refs] if saved is None else None
    types = [q[0] for q in patterns] if patterns else saved["types"]
    assert len(types) == len(refs)
    records = []
    hist = Counter()
    counts = defaultdict(Counter)
    sizes = Counter()
    active = set()
    for index, (row, insertion, label, slope) in enumerate(cases(data)):
        block = row[0]
        active.add(block)
        edges = full(data, row, insertion)
        record = witness(edges, patterns[block]) if patterns else saved["paths"][index]
        sizes[check(edges, record)] += 1
        hist[slope] += 1
        counts[label][slope] += 1
        records.append(record)
    assert active == set(range(len(refs)))
    result = json.loads(
        json.dumps(
            {
                "source_digest": digest(data),
                "types": types,
                "block_counts": Counter(types),
                "by_sector": counts,
                "fixed_label_total": hist,
                "labelled_total": {m: 6 * n for m, n in hist.items()},
                "used_vertices": sizes,
                "paths": records,
            }
        )
    )
    assert result["fixed_label_total"] == data["fixed_label_total"]
    assert result["labelled_total"] == data["labelled_total"]
    assert result["by_sector"] == {
        k: v for k, v in data["positions"].items() if k != "theta"
    }
    if saved is not None:
        assert saved == result
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    parser.add_argument("--source", type=Path)
    parser.add_argument("--verify-only", action="store_true")
    args = parser.parse_args()
    obj = compute(
        args.source or args.out,
        read_result(TARGET, args.out) if args.verify_only else None,
    )
    if not args.verify_only:
        save_result(TARGET, obj, args.out)
    print(len(obj["paths"]), "explicit subdivisions", obj["fixed_label_total"])
    print(obj["block_counts"], obj["used_vertices"])
