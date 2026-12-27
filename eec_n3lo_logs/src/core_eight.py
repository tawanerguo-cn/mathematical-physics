"""Single multiscale polygon cuts at N=8 in the flavour-core catalogue."""

import argparse
from collections import Counter
from itertools import combinations, permutations, product
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

from common import RESULTS, ROOT, digest, read_result, save_result
from external import profile_input
from flavour_core import sides
from graphs import bits, shape, simple
from trees8 import read_profiles


def normalize(bridges, loop, bubbles):
    """Return a labelled support and inverse maps back to the original cut."""
    n, rank, trees, forests = loop
    assert 3 <= n <= 5 and rank == 1 and trees == tuple((j,) for j in range(n))
    bubbles = tuple(sorted((1 << i) | (1 << j) for i, j in bubbles))
    # In this catalogue the children of each cut bubble have a common parent
    # on both sides. No polynomial separates the two labels.
    colours = [0] * 8
    families = (bridges, tuple(v for _, v in forests), bubbles)
    for b in bubbles:
        assert b in bridges and all(v & b in (0, b) for group in families for v in group)
    for _ in range(8):
        tags = [
            (
                colours[i],
                tuple(sorted((j, tuple(sorted(colours[x] for x in bits(v))))
                             for j, group in enumerate(families) for v in group if v >> i & 1)),
            )
            for i in range(8)
        ]
        palette = sorted(set(tags))
        nxt = [palette.index(x) for x in tags]
        if colours == nxt:
            break
        colours = nxt
    best = None
    for groups in product(*(permutations([i for i in range(8) if c == colours[i]])
                            for c in sorted(set(colours)))):
        raw = sum(groups, ())
        priority = tuple(i for i in raw if any(v >> i & 1 for v in bubbles))
        legs = ()
        for i in priority:
            if i not in legs:
                b, = (t for t in bubbles if t >> i & 1)
                legs += tuple(j for j in raw if b >> j & 1)
        legs += tuple(i for i in raw if i not in legs)
        assert len(legs) == 8
        def convert(v):
            return sum(1 << i for i, j in enumerate(legs) if v >> j & 1)
        names = {tuple(t): convert(v) for t, v in forests}
        # Edge labels here are independent of the cyclic ordering. An absent
        # two-forest is represented by zero and never used as a mask.
        z, edges = min(
            (tuple(names.get(tuple(sorted((p[i], p[j]))), 0)
                   for j in range(n) for i in range(j)), p)
            for p in permutations(range(n))
        )
        key = (tuple(sorted(map(convert, bridges))), n, z,
               tuple(sorted(map(convert, bubbles))))
        if best is None or key < best[0]:
            best = key, legs, edges
    return best


def catalogue(data):
    table = {}
    counts = Counter()
    for idx, cut in enumerate(data["cuts"]):
        if cut["N"] != 8 or cut["k0"] < 7:
            continue
        actual = []
        x, y = [shape(s, actual) for s in sides(data, cut)]
        e, p, loops = simple(8, x[0] + y[0], x[1] + y[1])
        if len(loops) > 1 or (loops and loops[0][1] != 1):
            continue
        assert cut["k0"] == 7 and len(actual) == len(loops) == 1 and not p
        key, legs, edges = normalize(e, loops[0], cut["bubbles"])
        row = [idx, legs, tuple(actual[0][j] for j in edges)]
        table.setdefault(key, []).append(row)
        counts[key[1], len(key[3])] += 1
    return sorted(table.items()), [[k, h, v] for (k, h), v in sorted(counts.items())]


def scan(table, profiles, direct=False):
    lines = [str(len(table))]
    for (bridges, k, z, bubbles), _ in table:
        assert bubbles == tuple(3 << (2*j) for j in range(len(bubbles)))
        fields = [k, len(bridges), len(bubbles), *bridges, *z, *bubbles]
        lines.append(" ".join(map(str, fields)))
    lines.append(profile_input(8, profiles))
    cache = ROOT / ".tmp" / ".tmp_n3lo_logs" / "core_eight"
    cache.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=cache) as d:
        exe = Path(d) / ("core_eight.exe" if sys.platform == "win32" else "core_eight")
        src = Path(__file__).resolve().with_suffix(".cpp")
        env = dict(os.environ, TEMP=d, TMP=d, TMPDIR=d)
        subprocess.run([os.environ.get("CXX", "g++"), "-O3", "-std=c++17",
                        str(src), "-o", str(exe)], check=True, cwd=d, env=env)
        args = [str(exe)] + (["--direct"] if direct else [])
        proc = subprocess.run(args, input="\n".join(lines), check=True,
                              stdout=subprocess.PIPE, text=True, cwd=d)
    return proc.stdout.splitlines()



def original_columns(example, table, data, profiles):
    """Verify each lab witness in the original cut, with duplicate bridge columns."""
    import numpy as np
    from external import rank
    from graphs import sep

    (bridge_set, k, _, _), variants = table[example["shape"]]
    e, lam = profiles[example["profile"]]
    labels = example["labels"]
    d = dict(zip((*bridge_set, 255), example["bridges"], strict=True))
    records = []
    for ix, legs, ring in variants:
        sources, lengths = [], []
        units = np.eye(25, dtype=np.int64)
        columns = {}
        for side in sides(data, ix):
            for j, edge in enumerate(side[2]):
                col = units[9 + len(lengths)]
                columns[edge] = col
                if edge in ring:
                    lengths.append(example["cycle"][ring.index(edge)])
                else:
                    mask, = sep(side, {j})
                    u = sum(1 << i for i, orig in enumerate(legs) if mask >> orig & 1)
                    lengths.append(d[u])
                    sources.append((mask, col))
        assert len(lengths) == len(columns) == 15
        sources.append((255, units[-1]))
        direction = np.array(e + [lam[0][1]] + lengths + [0], dtype=np.int64)
        pivot = columns[ring[example["cycle"].index(max(example["cycle"]))]]
        equations = [units[j] for j in range(8) if not e[j]]
        equations.extend(columns[t]-pivot for t in ring
                         if (columns[t]-pivot) @ direction == 0)
        for side in sides(data, ix):
            seen = []
            block = shape(side, seen)[1]
            for (_, _, _, forests), edges in zip(block, seen, strict=True):
                for (i, j), mask in forests:
                    sources.append((mask, columns[edges[i]]+columns[edges[j]]-pivot))
        order = [labels[legs.index(i)] for i in range(8)]
        edges = [(0, j, -units[j]) for j in range(1, 8)]
        for mask, col in sources:
            for i, j in combinations((order[t] for t in bits(mask)), 2):
                edges.append((i, j, col-units[i]-units[j]))
        levels = [[-100] * 8 for _ in range(8)]
        for i, j, row in edges:
            levels[i][j] = levels[j][i] = max(levels[i][j], int(row @ direction))
        for mid in range(8):
            for i, j in combinations(range(8), 2):
                levels[i][j] = levels[j][i] = max(levels[i][j], min(levels[i][mid], levels[mid][j]))
        assert all(levels[i][j] == lam[i][j] for i, j in combinations(range(8), 2))
        edges.append((0, 1, units[8]))
        tree = [[] for _ in range(8)]
        for i, j, row in sorted(edges, key=lambda x: -int(x[2] @ direction)):
            stack = [(i, -1, [])]
            while stack:
                cur, prev, path = stack.pop()
                if cur == j:
                    equations.extend(row-p for p in path if (row-p) @ direction == 0)
                    break
                stack.extend((v, cur, path+[arc]) for v, arc in tree[cur] if v != prev)
            else:
                tree[i].append((j, row))
                tree[j].append((i, row))
        arr = np.array(equations)
        assert not (arr @ direction).any()
        assert rank(arr.tolist()) == 24
        records.append(dict(cut=ix, order=order, lengths=lengths, rank=24))
    return records


STAGES = ("profiles", "placements", "cover", "connected", "lab",
          "screen", "vertices", "active", "matches", "rigid")


def assemble(table, counts, profiles, lines, data):
    """A row gives all bridge and ring orders in the canonical support."""
    summary, audit, hits, examples = [], [], [], []
    for line in lines:
        tag, *fields = line.split()
        row = list(map(int, fields))
        if tag == "S":
            summary.append(row)
        elif tag == "A":
            assert row[0] == len(audit) and len(row) == 6
            audit.append(row)
        else:
            if tag == "W":
                mark = row.pop(0)
            else:
                assert tag == "X"
            shape_id, profile, *rest = row
            (bridges, k, z, bubbles), _ = table[shape_id]
            labels = rest[:8]
            assert sorted(labels) == list(range(8))
            e, lam = profiles[profile]
            orders = rest[8:9+len(bridges)]
            cycle = rest[9+len(bridges):9+len(bridges)+k]
            c = rest[9+len(bridges)+k:]
            def cap(v):
                slots = [labels[i] for i in bits(v)]
                return min(e[a] + e[b] + lam[a][b]
                           for a in slots for b in slots if a < b)
            assert orders == list(map(cap, (*bridges, 255))) and orders[-1] == 0
            assert len(cycle) == k
            for j in range(k):
                for i in range(j):
                    u = z[j*(j-1)//2+i]
                    if u:
                        assert cycle[j]+cycle[i]-max(cycle) <= cap(u)
            item = dict(shape=shape_id, profile=profile, labels=labels,
                        bridges=orders, cycle=cycle)
            if tag == "W":
                assert not c and mark in (0, 1)
                loc = labels.index(mark)
                assert loc < 2*len(bubbles) and e[mark] > e[labels[loc^1]]
                item["physical"] = original_columns(item, table, data, profiles)
                examples.append(dict(mark=mark, **item))
            else:
                assert len(c) == 7 and c[6] > 0 and c[:6].count(0) >= 2
                hits.append(dict(c=c, **item))
    total, = summary
    stats = dict(zip(STAGES, total, strict=True))
    assert stats["matches"] == len(hits)
    assert stats["connected"] >= stats["rigid"] >= stats["lab"] >= stats["screen"]
    assert len(audit) == 4 and sum(row[1] for row in audit) == stats["profiles"] * 28
    stats["shapes"] = len(table)
    stats["cuts"] = sum(len(rows) for _, rows in table)
    stats["measurements"] = 28 * stats["cuts"]
    assert stats["cuts"] == sum(x[2] for x in counts)
    obj = {
        "summary": stats,
        "inputs": {"cuts": digest(data["cuts"]), "profiles": digest(profiles)},
        "counts": counts,
        "supports": table,
        "audit": audit,
        "lab_examples": examples,
        "hits": hits,
    }
    return json.loads(json.dumps(obj))


def compute(base=RESULTS, direct=False):
    data = read_result("flavour_core.json.gz", base)
    table, counts = catalogue(data)
    profiles = read_profiles(8, base)
    return assemble(table, counts, profiles, scan(table, profiles, direct), data)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    parser.add_argument("--direct", action="store_true",
                        help="check full columns even if the fixed-length test fails")
    args = parser.parse_args()
    result = compute(direct=args.direct)
    save_result("core_eight.json.gz", result, args.out)
    print(result["summary"])
    print(result["audit"])
