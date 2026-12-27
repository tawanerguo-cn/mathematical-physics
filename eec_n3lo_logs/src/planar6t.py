"""K3,3 certificates on the six-leg theta records after removing both marked edges."""
import argparse
from collections import Counter
from pathlib import Path
from common import RESULTS, read_result, save_result, digest
from theta6_compare import decode


def select(arms, tree):
    # The root receives precisely the leaves external to the theta block.
    outside = 63 ^ sum(sum(part) for part in arms)
    restricted = [tuple(y for m in part if (y := (m or outside) & 60)) for part in arms]
    assert sum(sum(a) for a in restricted) == 60
    if all(restricted):
        groups = [sum(a) for a in restricted]
        return sum(m & -m for m in groups), -1
    drop = next(i for i, a in enumerate(restricted) if not a)
    first, second = [a for i, a in enumerate(restricted) if i != drop]
    x, y, z, t = first + second[::-1]
    assert all(m.bit_count() == 1 for m in (x, y, z, t))
    # On the opposite tree the quartet has exactly this split.
    splits = {min(m & 60, 60 ^ (m & 60)) for m in tree if (m & 60).bit_count() == 2}
    assert splits == {min(x | z, y | t)}
    return 60, drop


def check(arms, sides, mask, drop):
    # Independent subgraph test on the actual 14 vertices and 20 individual
    # edges. A detached forest, including isolated points, is harmless.
    adj = [0]*14

    def add(i, j):
        assert i != j and not (adj[i] >> j & 1)
        adj[i] |= 1 << j
        adj[j] |= 1 << i

    (_, left, tree), (_, right, theta) = sides
    assert len(tree) == 4 and len(theta) == 10
    lo = sum(1+len(a) for a in arms[:drop]) if drop >= 0 else len(theta)
    hi = lo+1+len(arms[drop]) if drop >= 0 else lo
    for x, y, _ in tree:
        add(x, y)
    for k, (x, y, _) in enumerate(theta):
        if not lo <= k < hi:
            add(x+5, y+5)
    assert mask & 3 == 0
    for j in range(2, 6):
        if mask >> j & 1:
            add(left[j], 5+right[j])

    # Peel degree 0/1 and suppress degree 2, without identifying the two roots.
    active = set(range(14))
    todo = [i for i in range(14) if adj[i].bit_count() <= 1]
    while todo:
        i = todo.pop()
        if i not in active:
            continue
        active.remove(i)
        if adj[i]:
            j = adj[i].bit_length()-1
            adj[j] ^= 1 << i
            adj[i] = 0
            if adj[j].bit_count() == 1:
                todo.append(j)
    for i in sorted(active):
        if adj[i].bit_count() != 2:
            continue
        x = (adj[i] & -adj[i]).bit_length()-1
        y = adj[i].bit_length()-1
        adj[x] ^= 1 << i
        adj[y] ^= 1 << i
        adj[i] = 0
        active.remove(i)
        add(x, y)
    assert len(active) == 6
    one, other = sorted({adj[j] for j in active})
    assert one.bit_count() == other.bit_count() == 3 and not one & other
    assert one | other == sum(1 << j for j in active)
    for j in active:
        assert adj[j] == (other if one >> j & 1 else one)
    return one, other


def compute(base=RESULTS):
    data = read_result("theta6.json.gz", base)
    proofs, classes, counts = [], {}, Counter()
    for index, row in enumerate(data["records"]):
        if not row[29]:
            assert row[29:] == [0, 0]
            continue
        arms = data["arms"][str(row[8])]
        tree = tuple(v >> 8 for v in row[19:23])
        mask, drop = select(arms, tree)
        # Ignoring orders, the same ordinary bridge lists and the same
        # three ordered paths reconstruct identical numbered graphs.
        key = (row[8], *tree, *(v >> 8 for v in row[23:27]))
        if key not in classes:
            classes[key] = check(arms, decode(data, index)["sides"], mask, drop)
        u, v = classes[key]
        proofs.append([index, mask, drop, u, v])
        m = 1+2*sum(row[:2])+sum(row[3:8])+row[27]
        t = m, row[0], row[1], mask.bit_count()
        counts[t, 0] += 1
        counts[t, 1] += row[28]
    census = [[*g, counts[g, 0], counts[g, 1]] for g in sorted({q[0] for q in counts})]
    assert len(proofs) == data["final"][5] == sum(line[4] for line in census)
    assert sum(row[-1] for row in census) == sum(row[-1] for row in data["slopes"])
    return dict(census=census, graphs=len(classes), proofs=proofs)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", type=Path, default=RESULTS)
    parser.add_argument("--out", type=Path, default=RESULTS)
    args = parser.parse_args()
    result = compute(args.base)
    save_result("planar6t.json.gz", result, args.out)
    print(result["census"], result["graphs"], digest(result))

