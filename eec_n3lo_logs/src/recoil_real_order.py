"""Section 139. Coupled endpoint powers of the real recoil-splitting sector."""
import argparse
from collections import Counter
from functools import lru_cache
from itertools import product
from pathlib import Path

from common import RESULTS, digest, read_result, save_result
from single_shapes import parent, unpack

H, J, B, A, D = 1, 32, 4, 64, 128
C, AD, HARD = H | J, A | D, H | J | B | A | D
OUT = "recoil_real_order.json"
AXES = [(x, j, t, l) for x, j, t, l in product(range(2), repeat=4)
        if t+l <= 1 and x+j+t+l > 0]
T_AXIS, RHO_AXIS = (0, 0, 1, 0), (0, 0, 0, 1)
J_AXIS, JT, JR = (0, 1, 0, 0), (0, 1, 1, 0), (0, 1, 0, 1)


@lru_cache(None)
def trees(mask):
    if mask.bit_count() == 1:
        return ((),)
    result = []
    i = (mask-1) & mask
    while i:
        if i < (mask ^ i):
            for left in trees(i):
                for right in trees(mask ^ i):
                    result.append(tuple(sorted(left + right + (mask,))))
        i = (i-1) & mask
    return tuple(result)


@lru_cache(None)
def roots(tree):
    t = tree[:-1]
    faces = [i for i in t if not any(i != j and i & j == i for j in t)]
    if len(faces) == 1:
        faces.append(HARD ^ faces[0])
    assert len(faces) == 2 and sum(faces) == HARD
    return tuple(faces)


def shapes(base):
    data = read_result("single_shapes.json.gz", base)["by_id"]["113"]
    assert digest(data["fibres"]) == data["fibre_digest"]
    assert data["hard"] == HARD and data["soft"] == 24

    @lru_cache(None)
    def core(tree):
        r = {m & HARD for m in tree if (m & HARD).bit_count() > 1}
        return tuple(sorted(r | {HARD}))

    tables = Counter()
    for cell in data["fibres"]:
        for l, r, _ in unpack(cell, data["shares"]):
            marked = [parent(q, 2) & HARD for q in (l, r)]
            assert marked.count(J) == 1
            marked.remove(J)
            if marked[0] not in (0, B):
                continue  # D on the split arm already vanishes at generic powers.
            if not any((m & HARD) == AD and m & 24 for m in l):
                l, r = r, l
            assert any((m & HARD) == AD and m & 24 for m in l)
            assert not any((m & HARD) == AD and m & 24 for m in r)
            tables[core(l), core(r)] += 1
    assert sum(tables.values()) == 59130 + 27540
    return tables


def twice_bound(pair, axis, boost):
    """boost=0 or 1, in twice the power. Requires x+j>0."""
    x, j, t, l = axis
    assert x+j and boost <= t and t+l <= 1

    def grade(m):
        return min([2*x-boost if m & H else 99, 2*j-boost if m & J else 99,
                    2*l+boost if m & A else 99, boost if m & (B | D) else 99])

    def virtuality(m):
        if m == C:
            return x+j
        if m == AD:
            return 1+t
        a = m & AD
        g = min(x if m & H else 99, j if m & J else 99)
        z = l if a == A else 0
        if m & B and a:
            return min(t+z, g)
        assert g < 99 and m & (B | AD)
        return g+z

    inner = [m for tree in pair for m in tree[:-1]]
    scalar = j+3*x+2*t+l - sum(virtuality(m) for m in inner)
    # W, Z, U_A, U_B, P, U_N after cancelling phi and the daughter grade.
    fixed = 2*(2+j)+2*boost
    ends = sum(grade(m) for tree in pair for m in roots(tree))
    assert ends % 2 == 0
    return 2*scalar + fixed + sum(grade(m) for m in inner) + ends//2


def jet_witness(pair, axis):
    """Boundary of the recoil subgraph, for T or the exceptional joint J,T."""
    assert axis in (T_AXIS, JT)
    if axis == JT:
        assert all(C in tree for tree in pair)
    n = sum(not (m & C) for tree in pair for m in tree[:-1])
    direct = sum(not (m & C) for tree in pair for m in roots(tree))
    assert direct >= 1
    vertices, boundary = 4+n, 8-n
    fmin = direct + direct % 2
    scalar = 2-n
    lower = 2*scalar + vertices-boundary + fmin
    assert lower >= 2
    return n, direct, lower


def compute(base=RESULTS):
    pairs = [(l, r) for l in trees(HARD) if AD in l for r in trees(HARD)
             if C in l or C in r]
    source = shapes(base)
    assert len(pairs) == 495 and set(source) <= set(pairs)
    counts = Counter()
    table = {}
    critical = []
    jets = Counter()
    for pair in pairs:
        bounds = {}
        for axis in AXES:
            if axis == RHO_AXIS:
                continue
            if axis == T_AXIS:
                n, direct, value = jet_witness(pair, axis)
                jets[axis, n, direct] += 1
            else:
                value = max(twice_bound(pair, axis, a) for a in range(axis[2]+1))
                if axis == JT and value <= 0:
                    n, direct, value = jet_witness(pair, axis)
                    jets[axis, n, direct] += 1
            assert value >= 0 and (value > 0 or axis == J_AXIS)
            bounds[axis] = value
            key = "".join(map(str, axis))
            row = table.setdefault(key, [value, 0])
            row[0] = min(row[0], value)
            row[1] += int(value == 0)
        if bounds[J_AXIS] == 0:
            # No rho*T + G(...) on these graphs, including the exchanged daughter.
            for tree in pair:
                assert not any(m & C and m & B and (m & AD) in (A, D)
                               for m in tree[:-1])
            assert bounds[JR] > 0
            critical.append([[*tree[:-1]] for tree in pair])
        counts[AD in pair[1], bounds[J_AXIS] == 0] += 1
    assert len(critical) == 63 and sum(n for (a, _, _), n in jets.items() if a == JT) == 9
    return dict(input="single_shapes.json.gz", input_records=sum(source.values()),
                input_pairs=len(source), tested_pairs=len(pairs),
                axes="X,J,T,rho", columns=["minimum_twice_power", "zero_pairs"],
                power=table, tree_counts=[[int(i), int(j), n] for (i, j), n in sorted(counts.items())],
                jet_counts=[["".join(map(str, a)), m, f, n] for (a, m, f), n in sorted(jets.items())],
                j_critical=critical)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    result = compute(args.out)
    if args.check:
        assert result == read_result(OUT, args.out)
    else:
        save_result(OUT, result, args.out)
    print(digest(result), result["input_pairs"], result["power"], result["tree_counts"])
