"""One forbidden set of spectator adjacencies per seven-real rectangle.

Both measured edges are removed.  All checks act on the single-side sets,
never on the Cartesian products of tree and ring records.
"""
import argparse
from collections import Counter
from functools import reduce
from itertools import combinations, permutations
from operator import and_
from pathlib import Path

from common import RESULTS, digest, read_result

LEAVES = tuple(range(2, 7))
FULL = sum(1 << j for j in LEAVES)
EDGES = tuple(combinations(LEAVES, 2))
KINDS = ("star", "triangle", "square")


def edge(i, j):
    return 1 << EDGES.index((min(i, j), max(i, j)))


def pair(mask):
    side = mask & FULL
    if side.bit_count() == 3:
        side ^= FULL
    if side.bit_count() != 2:
        return 0
    return edge(*(i for i in LEAVES if side >> i & 1))


PAIR = tuple(pair(m) for m in range(128))


def cycle(vertices):
    return sum(edge(i, j) for i, j in zip(vertices, vertices[1:]+vertices[:1]))


def forbidden():
    # Check the finite five-point criterion also against all circular orders.
    patterns = []
    for i in LEAVES:
        for other in combinations([x for x in LEAVES if x != i], 3):
            patterns.append((0, sum(edge(i, x) for x in other)))
    patterns.extend((1, cycle(t)) for t in combinations(LEAVES, 3))
    patterns.extend((2, mask) for mask in sorted({cycle(t) for t in permutations(LEAVES, 4)}))
    assert len(set(patterns)) == len(patterns) == 45
    circles = {cycle(order) for order in permutations(LEAVES)}
    assert len(circles) == 12
    table = []
    for g in range(1 << len(EDGES)):
        chosen = next((i for i, (kind, m) in enumerate(patterns) if g & m == m), -1)
        assert (chosen < 0) == any(circle & g == g for circle in circles)
        table.append(chosen)
    return tuple(patterns), table


PATTERNS, OBSTRUCTION = forbidden()


def demand(arm):
    """Each bridge and each two-cycle-edge separation gives a connected split."""
    value = 0
    for m in arm[0]:
        value |= PAIR[m]
    if len(arm) == 3:
        groups, powers = arm[1:]
        assert len(groups)+1 == len(powers)
        assert sum(x.bit_count() for x in groups) == sum(groups).bit_count()
        for i in range(len(groups)):
            part = 0
            for j in range(i, len(groups)):
                part |= groups[j]
                value |= PAIR[part]
    else:
        assert len(arm) == 1 and len(arm[0]) == 5
    return value


def common(block):
    masks = [demand(arm) for arm in block["arms"]]
    return [reduce(and_, (masks[j] for j in ids)) for ids in block["sets"]]


def show(mask):
    return [list(e) for j, e in enumerate(EDGES) if mask >> j & 1]


def certificate(block, ordinal):
    assert 0 <= ordinal < len(block["hits"])
    groups = common(block)
    a, b, *_ = block["hits"][ordinal]
    index = OBSTRUCTION[groups[a] | groups[b]]
    assert index >= 0
    kind, mask = PATTERNS[index]
    return dict(rectangle=ordinal, sets=[a, b], sizes=[len(block["sets"][i]) for i in (a, b)],
                left=show(groups[a]), right=show(groups[b]), kind=KINDS[kind], proof=show(mask))


def counts(values):
    return [values[i] for i in range(len(KINDS))]


def real_rings(bank):
    summary, examples = [], {}
    boxes, pairs, slopes = Counter(), Counter(), Counter()
    groups_used = 0
    for p, b in enumerate(bank["blocks"]):
        if not b["hits"]:
            assert not b["stats"]["pairs"]
            continue
        a, beta, w, s, lo = b["base"]
        assert w == 1 and lo == 0
        groups = common(b)
        groups_used += len(groups)
        sizes = list(map(len, b["sets"]))
        proof = bytearray()
        xcount, ncount = Counter(), Counter()
        for j, (x, y, top, *shares) in enumerate(b["hits"]):
            index = OBSTRUCTION[groups[x] | groups[y]]
            assert index >= 0, (p, j, x, y, show(groups[x]), show(groups[y]))
            kind, mask = PATTERNS[index]
            assert not mask & ~(groups[x] | groups[y])
            proof.append(index)
            size = sizes[x]*sizes[y]
            m = w+2*(a+beta)+s+top
            slopes[m, a, beta] += size
            xcount[kind] += 1
            ncount[kind] += size
            if kind not in examples:
                examples[kind] = dict(profile=p, **certificate(b, j))
        assert sum(xcount.values()) == b["stats"]["rectangles"]
        assert sum(ncount.values()) == b["stats"]["pairs"]
        boxes.update(xcount)
        pairs.update(ncount)
        summary.append([p, *counts(xcount), *counts(ncount), digest(proof.hex())])
    assert sum(boxes.values()) == bank["summary"]["counts"]["rectangles"] == 81802
    assert sum(pairs.values()) == bank["summary"]["counts"]["pairs"] == 4389720
    assert sorted((str(a), str(b), str(m), n) for (m, a, b), n in slopes.items()) == sorted(
        map(tuple, bank["summary"]["slopes"]))
    return dict(groups=groups_used, by_profile=summary, rectangles=counts(boxes),
                pairs=counts(pairs), examples=[examples[k] for k in range(3)],
                slopes=[[*k, v] for k, v in sorted(slopes.items())])


def one_scale(bank, trees):
    from ring7 import theta
    rows = trees["matches"]
    ref = bank["one_scale"]
    assert len(rows) == ref["tree_pairs"] == 13500 and digest(rows) == ref["tree_sha256"]
    underlying, expanded, positions = Counter(), Counter(), Counter()
    for row in rows:
        profile = trees["profiles"][row[0]]
        left, right = row[1:6], row[6:11]
        index = OBSTRUCTION[demand([left]) | demand([right])]
        assert index >= 0
        kind = PATTERNS[index][0]
        underlying[kind] += 1
        for t in (left, right):
            for m in [*t, 127]:
                d = theta(profile, m)
                positions["bubble", d] += 1
                expanded[kind] += 1
                if m.bit_count() == 2:
                    positions["triangle", d] += 1
                    expanded[kind] += 1
    assert [[*k, n] for k, n in sorted(positions.items())] == ref["by_kind_and_order"]
    assert sum(expanded.values()) == ref["pairs"] == 220176
    return dict(tree_pairs=counts(underlying), inserted=counts(expanded),
                by_kind_and_order=ref["by_kind_and_order"])


def compute(base=RESULTS):
    bank = read_result("ring7.json.gz", base)
    trees = read_result("tree_fibre.json.gz", base)["7"]
    return dict(labels=list(LEAVES), kinds=list(KINDS), true=real_rings(bank),
                one_scale=one_scale(bank, trees))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--base", type=Path, default=RESULTS)
    cli.add_argument("--rectangle", nargs=2, type=int, metavar=("PROFILE", "ROW"))
    opt = cli.parse_args()
    if opt.rectangle:
        profile, ordinal = opt.rectangle
        print(certificate(read_result("ring7.json.gz", opt.base)["blocks"][profile], ordinal))
    else:
        result = compute(opt.base)
        print(result["kinds"])
        print("groups", result["true"]["groups"], "rectangles", result["true"]["rectangles"])
        print("ring pairs", result["true"]["pairs"], "one-scale", result["one_scale"])
        for row in result["true"]["by_profile"]:
            print(*row[:-1])
        for example in result["true"]["examples"]:
            print(example)
        print("digest", digest(result))
