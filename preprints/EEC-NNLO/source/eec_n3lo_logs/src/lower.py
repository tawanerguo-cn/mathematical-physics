"""Lower bare orders entering angle-independent UV counterterms at fourth order.

For three partons the labels of both detectors stay fixed. For more partons
include every detector choice after joining the two sides of the cut.
"""

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from common import RESULTS, digest, freeze, read_result, save_result
from fan import certify
from graphs import canonicalkey, combine, contractall, extend, graphN, mono, pairshapes, treeall


def catalog():
    table = {}
    for n in range(3, 6):
        graphs = treeall(n)
        sides = []
        for ell in range(6 - n):
            if ell:
                graphs = extend(n - 1 + 2 * (ell - 1), graphs)
            choices = contractall(graphs) if n == 3 else graphs
            keys = {canonicalkey(key) for g in choices if (key := graphN(g, n)) is not None}
            sides.append(keys)
        for k in range(n - 2, 4):
            loops = k + 2 - n
            for left in range(loops // 2 + 1):
                one = sides[left] if n == 3 else mono(n, sides[left])
                two = sides[loops - left]
                combined = {combine(a, b) for a in one for b in two}
                table[k, n, left] = sorted(combined) if n == 3 else pairshapes(n, combined)
    return dict(sorted(table.items()))


def summary(records):
    groups = {}
    tot = Counter()
    nr = 0
    for row in records:
        k, n, left, i = row["id"]
        key = f"{k},{n},{left}"
        g = groups.setdefault(key, dict(families=0, rays=0, pairs=0, slopes=[0] * k))
        assert g["families"] == i
        g["families"] += 1
        rays = row["rays"]
        for q in rays:
            v = q["slope"]
            assert 1 <= v <= k
            g["slopes"][v - 1] += 1
            g["rays"] += 1
            nr += 1
        for a, b, face, m in row["conflicts"]:
            assert a in face and b in face and m in face
            assert rays[m]["slope"] < rays[a]["slope"] == rays[b]["slope"]
            g["pairs"] += 1
        tot[k] += 1
    assert set(tot) == {1, 2, 3}
    return dict(
        families=len(records), orders=dict(tot), rays=nr, groups=groups, record_digest=digest(records)
    )


def generate(base=RESULTS, jobs=2):
    def process(q):
        k, n, left, i, graph = q
        return dict(id=[k, n, left, i], key=graph, **certify(graph, n, k))

    todo = [(*group, i, key) for group, keys in catalog().items() for i, key in enumerate(keys)]
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        rows = list(pool.map(process, todo))
    s = summary(rows)
    save_result("lower.json.gz", rows, base)
    save_result("lower_summary.json", s, base)
    return s


def verify(base=RESULTS, ranks=False, regenerate=False):
    rows = read_result("lower.json.gz", base)
    s = summary(rows)
    assert digest(s) == digest(read_result("lower_summary.json", base))
    if regenerate:
        table = catalog()
        assert len(rows) == sum(map(len, table.values()))
        assert set(s["groups"]) == {",".join(map(str, t)) for t in table}
    for row in rows:
        k, n, left, i = row["id"]
        key = freeze(row["key"])
        if regenerate:
            assert key == table[k, n, left][i]
        if ranks:
            dat = certify(key, n, k, stored=row["rays"])
            assert row["rays"] == dat["rays"] and row["conflicts"] == dat["conflicts"]
    return s


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    p.add_argument("--jobs", type=int, default=3)
    a = p.parse_args()
    print(generate(a.out, a.jobs))
