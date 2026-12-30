"""Independent fixed-order tests of the all-loop three-body uncrossing lemma."""

from itertools import combinations
from collections import Counter
from common import RESULTS, read_result, freeze, save_result


def scan(base=RESULTS):
    rows = read_result("fan_3.json.gz", base)
    stats = Counter()
    example = None
    for row in rows:
        E, p, L = freeze(row["key"])
        terms = []
        dim = 0
        for ne, ell, U, F in L:
            coeff = [(tuple(a + dim for a in t), 0) for t in U]
            coeff.extend((tuple(a + dim for a in t), int(M == 3)) for t, M in F)
            terms.append((ne, ell, coeff))
            dim += ne

        def metric(d):
            label = 1 + sum(k for M, k in p if M == 3)
            blocks = []
            for ne, l, coeff in terms:
                values = [sum(d[j] for j in ix) - c for ix, c in coeff]
                best = max(values)
                q = max(x for x, (ix, c) in zip(values, coeff) if len(ix) == l)
                label += best
                blocks.append((q, best, {i for i, t in enumerate(values) if t == best}))
            return label, blocks

        rays = []
        for ray in row["rays"]:
            assert ray["w"] == 1 and ray["v"][-2:] == [0, 1]
            d = [-t for t in ray["v"][:-2]]
            assert len(d) == dim and set(d) <= {0, 1}
            label, info = metric(d)
            assert label == ray["slope"] and all(q == a for q, a, I in info)
            rays.append((d, label, info))
            stats["rays"] += 1
        for (a, x, X), (b, y, Y) in combinations(rays, 2):
            if not all(P[2] & Q[2] for P, Q in zip(X, Y)):
                continue
            stats["common"] += 1
            low, H = metric(list(map(min, a, b)))
            high, J = metric(list(map(max, a, b)))
            assert low + high == x + y and low <= min(x, y)
            unusual = False
            for P, Q, h, j in zip(X, Y, H, J):
                delta = P[0] + Q[0] - h[0] - j[0]
                assert delta in (0, 1)
                assert h[0] == h[1] and j[0] + delta == j[1]
                assert P[2] & Q[2] <= h[2] & j[2]
                unusual |= bool(delta)
            if unusual:
                stats["common_defect"] += 1
            if x == y:
                assert low < x
                stats["same"] += 1
                if unusual:
                    stats["same_defect"] += 1
                    if example is None:
                        example = dict(id=row["id"], first=a, second=b, meet=low, join=high, slope=x)
    print(stats, example)
    assert (stats["rays"], stats["common"], stats["same"], stats["same_defect"]) == (
        13453,
        10817,
        487,
        210,
    )
    return dict(counts=dict(stats), example=example)


if __name__ == "__main__":
    save_result("threebody_check.json", scan())
