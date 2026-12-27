"""Check a three-terminal obstruction already in the compressed masks."""
import argparse
from itertools import combinations
from pathlib import Path

from common import RESULTS, digest, read_result, save_result
from trees8 import read_profiles, split


def check(profile, row):
    e, z = profile
    tag, _, _, _, c, den, ms = split(row)
    assert z[0][1] == 1 and den == 1
    n = {0, 1} | {i for i in range(2, 8) if z[0][i] >= 1}
    a = {i for i in range(8) if i not in n and not e[i]}
    x = set(range(8)) - n - a
    jet = {i for i in n if not e[i] and i >= 2}
    assert a and jet and x
    assert all(z[i][j] == 1 for i in (0, 1) for j in n if i != j)
    assert all(z[i][j] >= 1 for i, j in combinations(n, 2))
    assert all(z[i][j] == 0 for i in a | x for j in n)
    assert all(z[i][j] == 0 for i in a for j in x)
    if any(c[j-2] != e[j] + int(j in n) for j in range(2, 8)):
        assert tag in (114, 115, 461, 1081, 1082, 1428)
        return None

    def separated(terminals):
        return all(e[k] < max(e[i], e[j]) + z[i][j]
                   for i, j in combinations(n - terminals, 2) for k in x)

    if not separated(jet):
        assert tag in (52, 1019)
        jet |= {i for i in n if not e[i]}
        assert separated(jet)
    hard = jet | a
    masks = [(m, {i for i in range(8) if m >> i & 1}) for m in ms if m != 255]
    hits = []
    for i in x:
        group = {i}
        old = set()
        while old != group:
            old = group.copy()
            for _, g in masks:
                if not g & hard and g & group:
                    group.update(g & x)
        if i != min(group):
            continue
        near = []
        far = []
        for m, g in masks:
            if not g & group:
                continue
            if g & jet and not g & a:
                near.append((m, min(g & jet)))
            if g & a and not g & jet and all(z[y][w] > 0 for y, w in combinations(g & a, 2)):
                far.append((m, min(g & a)))
        for first in near:
            for left, right in combinations(far, 2):
                if left[1] != right[1] and not z[left[1]][right[1]]:
                    hits.append([sorted(group), first, left, right])
    assert hits, (tag, row)
    return min(hits)


def compute(base=RESULTS):
    source = read_result("trees8.json.gz", base)["8"]
    profiles = read_profiles(8, base)
    assert digest(profiles) == source["profiles_digest"]
    assert digest(source["matches"]) == source["match_digest"]
    cert, other = [], []
    total = 0
    for j, row in enumerate(source["matches"]):
        hit = check(profiles[row[0]], row)
        if hit is None:
            other.append(j)
        else:
            cert.append((j, *hit))
            total += row[2]
    assert total == 7520940 - 2 * 98784
    assert len(other) == 408
    return dict(input_digest=source["match_digest"], certified=cert, outside=other, total=total)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    answer = compute(args.out)
    path = "planar_trees_tripods.json.gz"
    if args.check:
        assert digest(answer) == digest(read_result(path, args.out))
    else:
        save_result(path, answer, args.out)
    print(len(answer["certified"]), answer["total"], digest(answer))
