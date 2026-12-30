"""Order-six Y insertions sharing an arm or meeting the mother leg.

The search here is over the specified assignments, not every order-six graph.
"""

from collections import Counter
from itertools import product
from pathlib import Path
import argparse
from common import RESULTS, save_result
import double_routes as dr
import tree_routes as tr


def arrangements():
    for z in dr.styles():
        if not z[2] and not z[3] and not z[6]:
            yield z


def category(s):
    w = len(s[0] + s[1])
    if w == 2:
        return "DD"
    if w == 1:
        return "DN" if s[4] else "DA"
    if len(s[4]) == 2:
        return "NN"
    return "NA" if s[4] else "AA"


def separate(s, word):
    sides = {"W": "R" if word[0] == "L" else "L", "Z": "R" if word[1] == "L" else "L"}
    split = [
        set(j for j in row if sides[j] != t) for row, t in ((s[0] + s[1], word[3]), (s[4], word[2]))
    ]
    return [q for q in split if q]


def bump(s, word, sides, c, across, split, order):
    for t in split:
        nodes = t | {a for a, b in dr.MARK if b in t}
        for step in (1, -1):
            sg = []
            for root, pts, edges, at in sides:
                adjust = [(i, j, 10 * d + step * int(i in nodes or j in nodes)) for i, j, d in edges]
                sg.append((root, pts, adjust, at))
            v, _, spec = tr.values(sg, [10 * x for x in c], 10)
            shift = (0, 0, 0, len(t), int("W" in t), int("Z" in t), len(t))
            yield v == tuple(10 * x + step * y for x, y in zip(order, shift)), (v, step, shift)


def signcheck(s, g, word, sides, c, across, rankcheck=True):
    u = len(c) - 4
    order, marks, spec = tr.values(sides, c)
    assert order == (0, -2 * (2 - u), -u, -u - 2, -1, -1, -u - 3)
    assert marks == ((1, 1), (1, 1))
    assert spec == (1, 1, 2, 2) + (2,) * u == tuple(g[-1][e] for e in across)
    split = separate(s, word)
    if rankcheck:
        chk = tr.test_direction(sides, c, 6)
        assert chk == dict(
            dim=18,
            rank=17 - len(split),
            corank=1 + len(split),
            slope=11,
            mD=-u,
            mU=-2 * (2 - u),
            mK=-u - 2,
            tie=True,
        ), (s, word, chk)
    assert all(z for z, _ in bump(s, word, sides, c, across, split, order))
    return not split


def block(slots, rankcheck=True):
    name, counts, idx, green = dr.template_block(slots, rankcheck=rankcheck, check=signcheck)
    expected = {"DD": 7, "DN": 7, "DA": 10, "NN": 7, "NA": 10, "AA": 13}
    assert len(idx) == 135
    assert len({tuple(w for w, i in item[-1]) for item in idx}) == 1
    assert len(idx[0][-1]) == expected[category(slots)]
    return name, counts, idx, green


def compute(reference=None, jobs=1, rankcheck=True):
    slots = list(arrangements())
    assert len(slots) == 20

    def flip(s):
        return (s[2], s[3], s[0], s[1], s[4], s[6], s[5])

    reps = list(dr.distinct_arms()) + slots
    assert len(set(reps)) == 29
    assert set(reps) | set(map(flip, reps)) == set(dr.styles())
    ans = dr.run_cases(slots, block, reference, jobs, rankcheck)
    stat = {key: Counter() for key in sorted(set(map(category, slots)))}
    for s in slots:
        stat[category(s)].update(ans["census"][dr.code(s)])
    ans["by_category"] = {k: dict(v) for k, v in stat.items()}
    return ans


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, default=RESULTS)
    ap.add_argument("--jobs", type=int, default=3)
    cfg = ap.parse_args()
    result = compute(jobs=cfg.jobs)
    save_result("shared_routes.json.gz", result, cfg.out)
    print({k: v for k, v in result.items() if k not in ("census", "witnesses", "labels")})
