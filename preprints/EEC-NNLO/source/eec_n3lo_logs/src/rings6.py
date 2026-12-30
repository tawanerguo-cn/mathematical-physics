"""Rebuild the N=6 list with two independent one-loop blocks, §55.

Use one process for the exact scans. All temporary compiler files live in
the project-local rings6 temporary directory. Python -O is unsupported.
"""
import argparse
from collections import Counter
from functools import lru_cache
from itertools import combinations
import os
from pathlib import Path
import subprocess
import sys
import tempfile

from common import ROOT, RESULTS, digest, read_result, save_result
from external import CATALOG
from graphs import bits
from moving_join import decorated, seen6

NAME = "rings6.json.gz"
WORK = ROOT / ".tmp" / ".tmp_n3lo_logs" / "rings6"
SOURCE = ROOT / "src" / "rings6.cpp"
FULL = 63
PAIR = [(i, j) for j in range(1, 6) for i in range(j)]


def order_table(e, z):
    return [
        min((e[i] + e[j] + z[i][j] for i, j in combinations(bits(m), 2)), default=None)
        for m in range(64)
    ]


def cycle_support(parts):
    k = len(parts) + 1
    forest = []
    for i, j in combinations(range(k), 2):
        mask = sum(parts[i:j])
        if mask.bit_count() >= 2:
            forest.append(((i, j), mask))
    return k, 1, tuple((i,) for i in range(k)), tuple(forest)


def decode(data, row, total=2):
    """Yield both arms as lists of (mask, d) and (ordered parts, cyclic d)."""
    p, left, i, j = row[:4]
    degrees = data["bridge_orders"][p]
    cur = 12
    out = []
    for layer, idx in ((left, i), (total - left, j)):
        masks, ids = data["levels"][layer][idx]
        rings = []
        for tag in ids:
            parts = data["cycles"][tag]
            stop = cur + len(parts) + 1
            rings.append((tuple(parts), tuple(row[cur:stop])))
            cur = stop
        out.append((tuple((m, degrees[m]) for m in masks), tuple(rings)))
    assert cur == len(row) - 1
    return tuple(out)


def raw_side(arm, insertion=None):
    """Return (root, vertex bitset, edges, attached vertices, d per edge).

    insertion=None or (kind, mask, order), where kind=2/3 for a single-
    scale bubble/triangle. A mask of 63 places a bubble at the current.
    The edge orders are growth orders, i.e. their negatives are valuations.
    """
    bridges, cycles = arm
    d = dict(bridges)
    indexed = {sum(parts): (parts, q) for parts, q in cycles}
    assert len(indexed) == len(cycles) and len(d) == len(bridges)
    edges, orders = [], []
    attached = [None] * 6
    vertices = 0
    kind, mask, power = insertion if insertion else (0, 0, 0)
    if insertion:
        assert kind in (2, 3)
        assert (mask == FULL and kind == 2 and power == 0) or d[mask] == power
        assert kind == 2 or mask.bit_count() == 2

    def vertex():
        nonlocal vertices
        vertices += 1
        return vertices - 1

    def edge(a, b, h):
        edges.append((a, b))
        orders.append(h)

    # The parent of a proper cluster is its minimal strict superset.
    children = {k: [] for k in (*d, FULL)}
    for k in (*d, 1, 2, 4, 8, 16, 32):
        parent = min((s for s in children if s != k and s & k == k), key=int.bit_count)
        children[parent].append(k)

    def grow(s, parent):
        if s.bit_count() == 1:
            attached[s.bit_length() - 1] = parent
            return
        if s == mask and kind == 2:
            start, stop = vertex(), vertex()
            if parent is not None:
                edge(parent, start, power)
            edge(start, stop, power)
            edge(start, stop, power)
            parent = stop
        v = vertex()
        if parent is not None:
            edge(parent, v, d[s] if s != FULL else 0)
        if s in indexed or (s == mask and kind == 3):
            parts, q = indexed.get(s, (sorted(children[s]), [power] * 3))
            assert sorted(parts) == sorted(children[s]) and len(q) == len(parts) + 1
            prev = v
            for part, order in zip(parts, q):
                t = vertex()
                edge(prev, t, order)
                grow(part, t)
                prev = t
            edge(prev, v, q[-1])
        else:
            assert len(children[s]) == 2
            for part in sorted(children[s]):
                grow(part, v)

    grow(FULL, None)
    loops = len(cycles) + int(insertion is not None)
    assert vertices == 5 + 2 * loops and len(edges) == 4 + 3 * loops
    assert None not in attached
    degree = Counter(i for pair in edges for i in pair)
    degree.update(attached)
    degree[0] += 1
    assert all(degree[i] == 3 for i in range(vertices))
    return 0, (1 << vertices) - 1, tuple(edges), tuple(attached), tuple(orders)


def raw_sides(data, record, *, mixed=False):
    """Recover both labelled graphs for a matches or insertions record."""
    if not mixed:
        return tuple(raw_side(t) for t in decode(data, record))
    pos, where, kind, mask, d, slope = record
    row = data["one_ring"][pos]
    assert slope == row[-1] + d
    return tuple(
        raw_side(t, (kind, mask, d) if i == where else None)
        for i, t in enumerate(decode(data, row, 1))
    )


def catalogue(exe):
    v = subprocess.check_output([exe, "--catalogue"], text=True, encoding="ascii")
    cycles, levels = [], [[], [], []]
    for line in v.splitlines():
        flag, *fields = line.split()
        if flag == "C":
            i, *parts = map(int, fields)
            assert i == len(cycles) and parts[0] < parts[-1]
            assert all(a & b == 0 for a, b in combinations(parts, 2))
            assert len(cycle_support(parts)[3]) >= 2
            cycles.append(parts)
        else:
            assert flag == "A"
            k, i, b, *row = map(int, fields)
            assert i == len(levels[k]) and len(row) == k + b
            assert b + sum(len(cycles[t]) + 1 for t in row[b:]) == 4 + 3 * k
            levels[k].append([row[:b], row[b:]])
    assert len(cycles) == 4636 and list(map(len, levels)) == [945, 11070, 16920]
    return cycles, levels


def run(exe, profiles, total):
    # The shared grounded reader keeps only the mask minima. Supply the
    # lab energies and angular tree as well, in exactly the same order.
    payload = "".join(" ".join(map(str, e + sum(z, []))) + "\n" for e, z in profiles)
    request = f"6 {len(profiles)}\n" + payload * 2
    out = subprocess.run(
        [exe, str(total)], input=request, text=True, encoding="ascii",
        stdout=subprocess.PIPE, check=True,
    ).stdout
    rows, sides, stats = [], [], []
    counts = Counter()
    for line in out.splitlines():
        flag, *fields = line.split()
        row = list(map(int, fields))
        if flag == "X":
            rows.append(row)
            counts[tuple(row[:2])] += 1
        elif flag == "P":
            assert row[0] == len(sides) and len(row) == 10
            sides.append(row[1:])
        else:
            assert flag == "S" and len(row) == 9
            assert row[-1] == counts[tuple(row[:2])]
            p, k = row[:2]
            x, y = (sides[p][3 * l + 1] for l in (k, total - k))
            assert row[3] == (x * (x + 1) // 2 if k == total - k else x * y)
            stats.append(row)
    assert len(sides) == len(profiles)
    assert len(stats) == len(profiles) * (total // 2 + 1)
    assert len(rows) == sum(row[-1] for row in stats)
    rows.sort()
    assert all(a < b for a, b in zip(rows, rows[1:]))
    return rows, sides, stats


def align_one_ring(data, base):
    original = seen6(base, CATALOG)
    assert len(original) == 6210 and all(len(rows) == 1 for rows in original.values())
    positions = []
    insertions = []
    by_slope = Counter()
    for j, row in enumerate(data["one_ring"]):
        p, k = row[:2]
        assert p in (0, 8) and k == 0 and row[-1] == 8
        assert row[4:9] == [0, 0, 1, 1, 1]
        (tree, none), (arm, ring) = decode(data, row, 1)
        assert not none and len(ring) == 1
        parts, d = ring[0]
        obj = decorated(cycle_support(parts), d)
        soft = data["profiles"][p][0].index(1)
        key = soft, tuple(row[4:8]), tree, arm, obj
        positions.append(original.pop(key)[0])
        for side, bridges in enumerate((tree, arm)):
            # Every proper bridge admits a bubble. A cluster with just
            # two leaves is an ordinary binary vertex in a reduced arm.
            for mask, power in (*bridges, (FULL, 0)):
                for kind in ((2, 3) if mask.bit_count() == 2 else (2,)):
                    slope = row[-1] + power
                    insertions.append([j, side, kind, mask, power, slope])
                    by_slope[side, kind, int(mask == FULL), slope] += 1
    assert not original and sorted(positions) == list(range(6210))
    assert len(insertions) == 61632
    return positions, insertions, [[*s, n] for s, n in sorted(by_slope.items())]


def verify_joint(data):
    cycles = data["cycles"]
    layouts = data["levels"]
    counts, maxima, raw = Counter(), Counter(), set()

    @lru_cache(None)
    def summary(p, k, idx, orders):
        # Each local mask contributes to every pair it contains. Check
        # the 15 joint slots independently of the bit-sliced C++ maximum.
        theta = data["bridge_orders"][p]
        bridges, blocks = layouts[k][idx]
        terms = [(m, theta[m]) for m in bridges]
        start = 0
        tops = []
        for tag in blocks:
            size, _, _, f = cycle_support(cycles[tag])
            d = orders[start : start + size]
            assert len(d) == size and min(d) >= 0
            start += size
            top = max(d)
            tops.append(top)
            for (i, j), mask in f:
                a = d[i] + d[j] - top
                assert a <= theta[mask]
                terms.append((mask, a))
        assert start == len(orders)
        height = tuple(
            max([0] + [a for s, a in terms if s >> i & 1 and s >> j & 1]) for i, j in PAIR
        )
        return height, tuple(tops)

    @lru_cache(None)
    def joint(p, a, b):
        h = [max(x, y) for x, y in zip(a, b)]
        e, z = data["profiles"][p]
        tight = sum(1 << t for t, (i, j) in enumerate(PAIR) if h[t] == e[i] + e[j] + z[i][j])
        return tight, sum(v << (2 * t) for t, v in enumerate(h))

    for row in data["matches"]:
        p, k, i, j = row[:4]
        assert p in (0, 8) and row[4:9] == [0, 0, 1, 1, 1]
        assert k in (0, 1)
        split = 12 + sum(len(cycles[t]) + 1 for t in layouts[k][i][1])
        a, b = tuple(row[12:split]), tuple(row[split:-1])
        left, top1 = summary(p, k, i, a)
        right, top2 = summary(p, 2 - k, j, b)
        tight, height = joint(p, left, right)
        assert row[9:12] == [tight, tight, height]
        tops = tuple(sorted(top1 + top2))
        assert tops in ((0, 2), (1, 2), (2, 2), (2, 3))
        assert row[-1] == 6 + sum(tops)
        counts[p, k, row[-1]] += 1
        maxima[(k, *tops)] += 1
        sides = ((k, i, a), (2 - k, j, b))
        assert k != 1 or i != j
        raw.add((p, *sorted(sides)))
    assert len(raw) == len(data["matches"]) == 254574
    assert all(counts[0, k, m] == counts[8, k, m] for k in range(2) for m in range(8, 12))
    return [[*s, n] for s, n in sorted(counts.items())], [[*s, n] for s, n in sorted(maxima.items())]


def verify_drawings(data):
    """Verify the inverse map on every undecorated arm and sampled cuts.

    This optional check uses the positive-network Hessian implementation
    instead of the projected row spaces of rings6.cpp. Only nonzero minors
    are used. The exhaustive two-chart scan does not need this dependency.
    """
    from graphs import shape, simple
    from local_rank import test_direction

    cycles = data["cycles"]
    levels = data["levels"]
    for k, arms in enumerate(levels):
        for bridges, ids in arms:
            arm = (
                tuple((m, 0) for m in bridges),
                tuple((tuple(cycles[t]), (0,) * (1 + len(cycles[t]))) for t in ids),
            )
            raw_side(arm)
    assert sum(
        1 + len(m) + sum(t.bit_count() == 2 for t in m) for m, _ in levels[1]
    ) == 54585
    assert sum(not (sum(cycles[x]) & sum(cycles[y])) for _, (x, y) in levels[2]) == 360
    sample = {}
    for row in data["matches"]:
        p, k, i, j = row[:4]
        if not k:
            x, y = levels[2][j][1]
            assert sum(cycles[x]) & sum(cycles[y])
        sample.setdefault((False, p, k, row[-1]), row)
    for row in data["insertions"]:
        pos, side, kind, mask, power, slope = row
        sample.setdefault((True, side, kind, mask == FULL, slope), row)
    assert len(sample) == 29
    for key, row in sample.items():
        mixed = key[0]
        v = data["one_ring"][row[0]] if mixed else row
        p, k, i, j = v[:4]
        layer = 1 if mixed else 2
        items = []
        for s, raw in enumerate(raw_sides(data, row, mixed=mixed)):
            root, vertices, edges, at, d = raw
            target, ids = levels[(k, layer - k)[s]][(i, j)[s]]
            masks, single, genuine = simple(6, *shape(raw[:4]))
            assert list(masks) == target and len(genuine) == len(ids)
            assert single == (((row[3], 1),) if mixed and row[1] == s and row[3] != FULL else ())
            items.append((root, list(bits(vertices)), [(a, b, -q) for (a, b), q in zip(edges, d)], at))
        answer = test_direction(items, v[4:8], 6)
        assert answer["slope"] == row[-1] and answer["tie"]
        assert (answer["rank"], answer["dim"]) == (17, 18)
    return len(sample)


def compute(base=RESULTS):
    profiles = read_result("order_profiles.json.gz", base)["6"]["profiles"]
    assert profiles == read_result("tree_fibre.json.gz", base)["6"]["profiles"]
    assert len(profiles) == 17 and all(z[0][1] == 1 for _, z in profiles)
    WORK.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=WORK) as tmp:
        exe = Path(tmp) / ("rings6.exe" if sys.platform == "win32" else "rings6")
        env = dict(os.environ, TEMP=tmp, TMP=tmp, TMPDIR=tmp)
        subprocess.run(
            [os.environ.get("CXX","g++"), "-std=c++17", "-O3", "-Wall", "-Wextra", "-o", exe, SOURCE],
            check=True, env=env,
        )
        cycles, levels = catalogue(exe)
        zero, sides0, stats0 = run(exe, profiles, 0)
        one, sides1, stats1 = run(exe, profiles, 1)
        two, sides2, stats2 = run(exe, profiles, 2)
    assert not zero and sides0 == sides1 == sides2
    result = dict(
        n=6, k=6, profiles=profiles, bridge_orders=[order_table(*p) for p in profiles],
        cycles=cycles, levels=levels, arms_by_profile=sides2,
        scans={"0": stats0, "1": stats1, "2": stats2},
        matches=two, one_ring=one, zero_rings=zero,
    )
    ids, insertions, attached = align_one_ring(result, base)
    result.update(order5_positions=ids, insertions=insertions, insertion_counts=attached)
    multiscale, maxima = verify_joint(result)
    result.update(by_slope=multiscale, by_maxima=maxima)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    parser.add_argument("--drawings-only", action="store_true")
    cfg = parser.parse_args()
    if cfg.drawings_only:
        print("Hessian checks", verify_drawings(read_result(NAME, cfg.out)))
        raise SystemExit
    result = compute(cfg.out)
    save_result(NAME, result, cfg.out)
    print(NAME, digest(result), flush=True)
    print(result["by_slope"], result["insertion_counts"], flush=True)
