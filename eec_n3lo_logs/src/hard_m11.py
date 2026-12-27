"""Section 128. Hard endpoint checks of the two-remote C0 and C1 families."""

import argparse
from collections import Counter, defaultdict
from itertools import product
from pathlib import Path

from common import RESULTS, digest, save_result
from hard_six import A, AB, ALL, AXES, B, N, parent, trees, virtuality
from hard_six import J as H
from hard_six import K as J

REMOTE = ("A+", "A-", "B+", "B-", "WN", "WA", "WB")
ORDINARY = ("L0", "L1", "R0", "R1", "extra", "rootL", "rootR")


def choices():
    """s and k use F and G, respectively. The hard mother is on the left."""
    for s, k in product(REMOTE, repeat=2):
        for reverse in range(1 + (s == k)):
            yield "C0-PQ", s, k, reverse
            yield "C0-QP", s, k, reverse
            yield "C1", s, k, reverse
    for s, k in product(ORDINARY, REMOTE):
        yield "C1-hard", s, k, 0


def graph(left, right, place, kind, s, k, reverse):
    block = {"S", "UA", "UB", "G"}
    roots = []
    edges = []
    extra_mask = 0
    if s in REMOTE:
        block.add("F")

    def chain(nodes, mode, mask=0):
        edges.extend((a, b, mode, mask) for a, b in zip(nodes, nodes[1:]))

    def sites(pos):
        values = [v for v, t in (("F", s), ("G", k)) if t == pos]
        return values[::-1] if reverse else values

    for side, tree in (("L", left), ("R", right)):
        if s == "root" + side:
            roots.append("F")
            chain(["F", (side, ALL)], "tree", ALL)
            extra_mask = ALL
        else:
            roots.append((side, ALL))
        for i, mask in enumerate(tree):
            nodes = [(side, parent(tree, mask))]
            if s == side + str(i):
                nodes.append("F")
                extra_mask = mask
                if mask == AB:
                    block.add("F")
            if side == "L" and mask == N and place == "N":
                nodes.append("UN")
                if s == "extra":
                    nodes.append("F")
                    extra_mask = mask
            chain([*nodes, (side, mask)], "tree", mask)
            if mask == AB:
                block.add((side, mask))
    for name in ("A", "B", "N"):
        chain(["S", *sites("W" + name), "U" + name], "soft")
    for name, mask in (("A", A), ("B", B)):
        mid = [*sites(name + "+"), "U" + name, *sites(name + "-")]
        chain([("L", parent(left, mask)), *mid, ("R", parent(right, mask))], "path", mask)
    for name, mask in (("h", H), ("j", J)):
        nodes = [("L", parent(left, mask))]
        if name == place:
            if s == "extra":
                nodes.append("F")
                extra_mask = mask
            nodes.append("UN")
        if name == "j":
            nodes.extend(kind[3:] if kind.startswith("C0") else "P")
        chain([*nodes, ("R", parent(right, mask))], "path", mask)
    if kind.startswith("C0"):
        chain(["P", "F"], "source")
        chain(["Q", "G"], "source")
    else:
        chain(["P", "M"], "pair")
        chain(["F", "M", "G"], "source")
    assert bool(extra_mask) == (kind == "C1-hard")
    degree = Counter(t for a, b, _, _ in edges for t in (a, b))
    assert len(edges) == 20 and len(degree) == 14
    assert all(n == (2 if t in roots else 3) for t, n in degree.items())
    return edges, block, roots, extra_mask


def check_block(edges, block, roots, r_ab, fusion, y, mask):
    adj = defaultdict(list)
    inner = boundary = 0
    for i, (a, b, _, m) in enumerate(edges):
        adj[a].append((i, b))
        adj[b].append((i, a))
        if (a in block) != (b in block):
            boundary |= 1 << i
        if a in block and b in block:
            inner += 1
        if a in block or b in block:
            assert m in (0, A, B, AB)
    omit = y - int(mask == AB)
    assert len(block) == 5 + r_ab - omit
    assert inner == 4 + 2 * r_ab - omit
    assert boundary.bit_count() == 7 - r_ab - omit
    root_bits = [sum(1 << i for i, _ in adj[t]) for t in roots]
    if not root_bits[0] & boundary:
        assert mask == ALL and roots[0] == "F"
    joint = sum(1 << i for i, _ in adj["M"]) if fusion else 0
    if fusion:
        assert joint.bit_count() == 3 and (joint & boundary).bit_count() == 2 - omit
    # All even fermion subgraphs on the actual incidence graph.
    queue = [roots[0]]
    path = {roots[0]: 0}
    tree = set()
    for a in queue:
        for i, b in adj[a]:
            if b not in path:
                queue.append(b)
                tree.add(i)
                path[b] = path[a] ^ (1 << i)
    assert len(path) == 14
    spans = [0]
    for i, (a, b, _, _) in enumerate(edges):
        if i not in tree:
            cycle = path[a] ^ path[b] ^ (1 << i)
            spans.extend([w ^ cycle for w in spans])
    assert len(spans) == len(set(spans)) == 128
    counts = Counter()
    for w in spans:
        if not all(w & r == r for r in root_bits):
            continue
        f = (w & boundary).bit_count()
        spent = int((w & joint & boundary).bit_count() == 2)
        assert f % 2 == 0 and (f >= 2 or omit)
        if spent:
            assert f >= 4 and not omit
        # C1: two already counted fermion numerators at the junction can
        # cost the extra unit. In that case the boundary has two extra slots.
        assert omit + f // 2 - spent >= 1
        counts[f, spent] += 1
    assert counts
    return counts

def evaluate(left, right, place, kind, s, k, reverse):
    edges, block, roots, mask = graph(left, right, place, kind, s, k, reverse)
    tree = left + right
    r_n, r_ab = tree.count(N), tree.count(AB)
    fusion = int(kind.startswith("C1"))
    w = int(s.startswith("W")) + int(k.startswith("W"))
    y = int(kind == "C1-hard")
    counts = check_block(edges, block, roots, r_ab, fusion, y, mask)
    arms = Counter(m for _, _, t, m in edges if t == "path")
    da, db = arms[A] - 1, arms[B] - 1
    assert da + db == 4 - w - y and min(da, db) >= 1
    soft = sum(t == "soft" for _, _, t, _ in edges)
    assert soft == 3 + w
    assert arms[J] - 1 - int(place == "j") - int(mask == J) == 2 - fusion
    checks = {}
    for axis in AXES:
        x, j, d = axis
        v, m = max(x, j), min(x, j)
        phi = {"h": x, "j": j, "N": m}[place]

        def power(t, x=x, j=j):
            return min(value for z, value in ((H, x), (J, j), (AB, 0)) if t & z)

        cost = sum(virtuality(z, x, j, d) for z in tree)
        if mask in (ALL, 0):
            c = 0
        elif mask in (H, J):
            c = v + phi
        else:
            c = virtuality(mask, x, j, d)
        omega = power(mask) if y else 0
        spare = y * (v + d + omega - c)
        assert spare >= 0
        # Scalar integer part, dimension slope, soft-mark shift.
        pieces = [
            (2 * j + 3 * x + d, 2 * (x + j) + d, 0),
            (5 * (v + d), 4 * (v + d), v + d),
            (2 * (4 * v + 2 * d), 4 * v + 2 * d, 0),
            (-soft * (2 * v + d), 0, 0),
            (-2 * fusion * (v + d), 0, 0),
            (-(2 - fusion) * (j + v + d), 0, 0),
            (-(da + db) * (v + d), 0, 0),
            (-v - phi - cost - c, 0, 0),
        ]
        scalar, slope, shift = map(sum, zip(*pieces))
        assert scalar == (
            fusion * j + 3 * x + (1 - fusion + y) * d
            + (y - fusion - w) * v - phi - cost - c
        )
        assert slope == 2 * (x + j) + 8 * v + 7 * d and shift == v + d
        assert slope - 4 * shift > 0
        if v:
            deg = defaultdict(list)
            for a, b, t, z in edges:
                val = v if t == "soft" else v + d if t in ("source", "pair") else power(z)
                deg[a].append(val)
                deg[b].append(val)
            numerator = sum(min(row) for row in deg.values())
            assert numerator == (
                (1 + w) * v + (2 - fusion) * j + fusion * (v + d)
                + phi + r_n * m + omega
            )
            net = scalar + numerator
            assert net == 2 * j + 3 * x + v + d + r_n * m - cost + spare
            if net == 0:
                assert axis == (0, 1, 1) and not y and cost == 4
                assert all(not z & H or z == N for z in tree)
                assert all(any(t & (A | B) for _, end, _, t in edges if end == root)
                           or any(t & (A | B) for end, _, _, t in edges if end == root)
                           for root in roots)
                assert 5 + sum(not z & H for z in tree) + len(roots) // 2 >= 8
                net += 1
        else:
            assert cost == r_ab and c == int(mask == AB)
            net = min(scalar + fusion - spent
                      + (len(block) - (7 - r_ab - y + c) + f) // 2
                      for f, spent in counts)
        assert net > 0
        checks[axis] = net
    return checks, counts, (1 - w - fusion + y, 1 + fusion - y - da, 1 + fusion - y - db)


def rows(counts):
    return [[*key, n] for key, n in sorted(counts.items())]


def compute():
    full = trees()
    mothers = [tree for tree in full if N in tree]
    assert len(full) == 15 and len(mothers) == 3
    props = tuple(choices())
    assert len(set(props)) == len(props) == 217
    kinds, ff, powers = Counter(), Counter(), Counter()
    summary = {axis: Counter() for axis in AXES}
    for left, right, place in product(mothers, full, ("h", "j", "N")):
        for kind, s, k, reverse in props:
            checks, counts, power = evaluate(left, right, place, kind, s, k, reverse)
            kinds[kind] += 1
            for label, n in counts.items():
                ff[kind, *label] += n
            powers[kind, *power] += 1
            for axis, lower in checks.items():
                summary[axis][kind, lower] += 1
    n = sum(kinds.values())
    assert n == 29295 and all(sum(row.values()) == n for row in summary.values())
    return {
        "cases": n,
        "axes_tested": 7 * n,
        "families": dict(kinds),
        "remote": list(REMOTE),
        "extra": list(ORDINARY),
        "boundary_fermions_and_spent_joint": rows(ff),
        "time_left_right_integer_starts": rows(powers),
        "axes": {
            f"{x}{j}{d}": {
                "b_zeta_s_zeta_h": [2 * (x + j) + 8 * max(x, j) + 7 * d, max(x, j) + d, x],
                "minimum": min(t[1] for t in counts),
                "by_family_and_integer_bound": rows(counts),
            }
            for (x, j, d), counts in summary.items()
        },
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    result = compute()
    save_result("hard_m11.json", result, parser.parse_args().out)
    print(result["families"], result["axes_tested"], digest(result))
