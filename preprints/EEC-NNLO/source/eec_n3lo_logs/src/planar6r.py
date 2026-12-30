"""Section 78, six real legs and two separate single-loop blocks.

Reconstruct both arms from section 55. Delete both marked edges and one
maximum-order cycle edge. Certify a K3,3 using all four unmeasured edges.
The current roots are distinct and are not joined by any extra edge.
"""

import argparse
import hashlib
from collections import Counter
from functools import lru_cache
from pathlib import Path

from common import RESULTS, digest, read_result, save_result
from rings6 import decode, raw_side


FULL, FOUR = 63, 60
SOURCE = "rings6.json.gz"
EXPECTED = "58a824d831f72d1402916b7173ee0aed8184e8769e0028697830fdc5c6b21c46"


def graph(size, edges, omit):
    adj = [[] for _ in range(size)]
    for idx, (a, b) in enumerate(edges):
        if idx not in omit:
            adj[a].append(b)
            adj[b].append(a)
    return adj


def traversal(adj):
    """Return a rooted spanning tree if connected, including parallel edges."""
    parent = [None] * len(adj)
    parent[0] = -1
    order = [0]
    for v in order:
        for w in adj[v]:
            if parent[w] is None:
                order.append(w)
                parent[w] = v
    return (order, parent) if len(order) == len(adj) else None


def cycle_slots(adj, leaves):
    """Peel a connected unicyclic arm; collect its six real labels by cycle slot."""
    queue = [i for i, x in enumerate(adj) if len(x) == 1]
    slot = leaves.copy()
    for v in queue:
        u = adj[v].pop()
        adj[u].remove(v)
        slot[u] |= slot[v]
        if len(adj[u]) == 1:
            queue.append(u)
    core = [i for i, x in enumerate(adj) if x]
    assert len(core) >= 2 and all(len(adj[i]) == 2 for i in core)
    if len(core) < 4:
        return ()
    start = core[0]
    v, prev, order = start, -1, []
    while True:
        order.append(v)
        a, b = adj[v]
        prev, v = v, (a if a != prev else b)
        if v == start:
            break
    assert sorted(order) == core and sum(slot[v] for v in order) == FULL
    return tuple(slot[v] & FOUR for v in order if slot[v] & FOUR)


def cards(raw):
    """All eligible local reductions, named by the discarded original edge."""
    _, vertices, edges, at, growth = raw
    size = vertices.bit_count()
    loops = len(edges) - size + 1
    assert 0 <= loops <= 2
    leaves = [0] * size
    for j, v in enumerate(at):
        leaves[v] |= 1 << j
    choices = []
    for number in range(-1, len(edges)):
        omit = () if number < 0 else (number,)
        rank = loops - len(omit)
        if rank not in (0, 1):
            continue
        adj = graph(size, edges, omit)
        walk = traversal(adj)
        if not walk:
            continue
        if rank == 0:
            order, parent = walk
            masks = leaves.copy()
            for vertex in reversed(order[1:]):
                masks[parent[vertex]] |= masks[vertex]
            assert masks[0] == FULL
            quartet = {min(v & FOUR, FOUR ^ (v & FOUR)) for v in masks if (v & FOUR).bit_count() == 2}
            (key,) = quartet
        else:
            # The residual adjacency after peeling is exactly the cycle.
            slots = cycle_slots(adj, leaves)
            if len(slots) != 4:
                continue
            assert all(x.bit_count() == 1 for x in slots) and sum(slots) == FOUR
            top = max(growth[j] for j, (u, v) in enumerate(edges) if j != number and adj[u] and adj[v])
            if top != 2:
                continue
            key = min(slots[0] | slots[2], slots[1] | slots[3])
        choices.append((rank, key, omit, 0 if number < 0 else growth[number]))
    return (size, edges, at), choices


def witness(left, right, slope, reduced=False):
    # A connected cut of one edge in a cactus removes just one cycle.
    # Require its growth to be m-8, and the remaining cycle to have top 2.
    hits = []
    for a, x, cut1, d1 in left:
        for b, y, cut2, d2 in right:
            if a + b != 1 or x != y or d1 + d2 != slope - 8:
                continue
            assert len(cut1) + len(cut2) == (0 if reduced else 1)
            hits.append((cut1, cut2, b, x))
    assert hits
    return hits


def check_subdivision(left, right, proof):
    """Direct graph check independent of the quartet and cyclic-order criteria."""
    cut1, cut2, _, _ = proof
    off, e1, a1 = left
    n2, e2, a2 = right
    adj = graph(off, e1, cut1)
    adj.extend([[off + v for v in row] for row in graph(n2, e2, cut2)])
    for bit, (v, w) in enumerate(zip(a1, a2)):
        if FOUR >> bit & 1:
            adj[v].append(off + w)
            adj[off + w].append(v)
    # Remove pendant edges, retaining the two current vertices as ordinary
    # vertices of the graph if they lie on one of the nine paths.
    queue = [v for v, neighbours in enumerate(adj) if len(neighbours) == 1]
    for v in queue:
        w = adj[v].pop()
        adj[w].remove(v)
        if len(adj[w]) == 1:
            queue.append(w)
    branch = [v for v, neighbours in enumerate(adj) if len(neighbours) == 3]
    assert len(branch) == 6 and all(len(x) in (0, 2, 3) for x in adj)
    neighbours = {}
    paths, used = [], set()
    for v in branch:
        targets = []
        for w in adj[v]:
            path = [v, w]
            while len(adj[w]) == 2:
                a, b = adj[w]
                w = a if a != path[-2] else b
                path.append(w)
                assert len(path) <= len(adj)
            targets.append(w)
            if v < w:
                for u in path[1:-1]:
                    assert u not in used
                    used.add(u)
                paths.append(path)
        neighbours[v] = set(targets)
        assert v not in targets and len(neighbours[v]) == 3
    B = neighbours[branch[0]]
    A = set(branch) - B
    assert len(A) == 3 and len(paths) == 9
    assert all(neighbours[v] == (B if v in A else A) for v in branch)
    assert len(used) == sum(len(x) == 2 for x in adj)
    return dict(parts=[sorted(A), sorted(B)], right_offset=off, paths=paths)


def compute(base=RESULTS):
    data = read_result(SOURCE, base)
    assert digest(data) == EXPECTED
    assert not data["zero_rings"] and len(data["one_ring"]) == 6210
    assert len(data["matches"]) == 254574 and len(data["insertions"]) == 61632

    @lru_cache(None)
    def arm(layout, extra):
        return cards(raw_side(layout, extra))

    def get(row, total, insert=None):
        p = row[0]
        assert p in (0, 8)
        sides = decode(data, row, total)
        tops = [max(q) for _, rings in sides for parts, q in rings]
        extra = [None, None]
        if insert:
            _, side, kind, mask, power, slope = insert
            assert power == data["bridge_orders"][p][mask] and slope == row[-1] + power
            extra[side] = kind, mask, power
            tops.append(power)
        else:
            slope = row[-1]
        assert slope == 6 + sum(tops)
        assert sorted(tops) == (sorted([2, slope - 8]) if len(tops) == 2 else [2])
        return arm(sides[0], extra[0]), arm(sides[1], extra[1])

    # Independent one-ring check before reinstating the single-scale block.
    for row in data["one_ring"]:
        (g, left), (h, right) = get(row, 1)
        (proof,) = witness(left, right, row[-1], reduced=True)
        check_subdivision(g, h, proof)

    counts, profile_counts, by_slope = Counter(), Counter(), Counter()
    choices, splits, both = Counter(), Counter(), Counter()
    examples = {}
    sha = hashlib.sha256()
    for name in ("matches", "insertions"):
        for index, record in enumerate(data[name]):
            slope = record[-1]
            if name == "matches":
                row = record
                group = "two_same" if row[1] == 0 else "two_opposite"
                (g, left), (h, right) = get(row, 2)
            else:
                pos, side, kind, mask, _, _ = record
                row = data["one_ring"][pos]
                assert row[1] == 0
                group = "root" if mask == FULL else ("bubble" if kind == 2 else "triangle")
                group += "_same" if side == 1 else "_opposite"
                (g, left), (h, right) = get(row, 1, record)
            proofs = witness(left, right, slope)
            proof = proofs[0]
            cut1, cut2, ring_side, pair = proof
            certificate = check_subdivision(g, h, proof)
            if name == "insertions":
                assert len(proofs) == kind
            (edge,) = cut1 + cut2
            where = int(bool(cut2))
            sha.update(bytes([where, edge, ring_side, pair]))
            choices[len(proofs)] += 1
            splits[pair] += 1
            if len({r[2] for r in proofs}) == 2:
                both[slope] += 1
            by_slope[slope] += 1
            counts[group, slope] += 1
            profile_counts[row[0], slope] += 1
            key = f"{group}_{slope}"
            if key not in examples:
                examples[key] = dict(
                    source=name, index=index, dropped_side=where, dropped_edge=edge,
                    cycle_side=ring_side, opposite_pair_mask=pair, **certificate,
                )
    assert by_slope == {8: 57474, 9: 102456, 10: 105516, 11: 50760}
    assert sum(by_slope.values()) == 316206
    assert set(splits) == {12, 20, 24}
    assert all(profile_counts[0, m] == profile_counts[8, m] for m in by_slope)
    return dict(
        source=SOURCE, source_digest=EXPECTED, certificate_sha256=sha.hexdigest(),
        rows=sum(by_slope.values()), reduced_one_ring=len(data["one_ring"]),
        retained_real_mask=FOUR, arm_catalogue=arm.cache_info().currsize,
        columns=["group", "m8", "m9", "m10", "m11"],
        counts=[[g, *(counts[g, m] for m in range(8, 12))] for g in sorted({g for g, _ in counts})],
        by_profile=[[p, *(profile_counts[p, m] for m in range(8, 12))] for p in (0, 8)],
        possible_deletions=[list(x) for x in sorted(choices.items())],
        either_cycle_side=[list(x) for x in sorted(both.items())],
        selected_opposite_pair=[list(x) for x in sorted(splits.items())],
        examples=examples,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS, help="directory for both source and output")
    cfg = parser.parse_args()
    result = compute(cfg.out)
    save_result("planar6r.json", result, cfg.out)
    print({k: v for k, v in result.items() if k != "examples"})
