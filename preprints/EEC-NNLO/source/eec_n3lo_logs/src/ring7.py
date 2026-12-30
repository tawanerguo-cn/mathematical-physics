"""Single-cycle versus tree, at order six. Resume complete solver blocks by profile."""
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, product
from pathlib import Path
import argparse
import os
import subprocess
import sys
import time

import external
import graphs
from common import RESULTS, ROOT, digest, read_result, save_result


WORK = ROOT / ".tmp" / ".tmp_n3lo_logs" / "ring7"
SOURCE = ROOT / "src"
FILES = ("ring7.cpp", "ring7_model.hpp", "ring7_rank.hpp", "fibre.cpp", "field.hpp")
STATS = ("cycle_orders", "attached_orders", "tree_groups", "ring_groups", "coarse",
         "connected", "lab_groups", "lab_pairs", "heights", "sections", "rectangles", "pairs")


def compiler():
    WORK.mkdir(exist_ok=True, parents=True)
    stem = "scan_" + digest([ (SOURCE / name).read_text(encoding="utf-8") for name in FILES])[:20]
    exe = stem + (".exe" if sys.platform == "win32" else "")
    if not (WORK / exe).is_file():
        env = dict(os.environ, TMPDIR=".", TEMP=".", TMP=".")
        subprocess.run([os.environ.get("CXX","g++"), "-O3", "-std=c++17", "-o", exe, "../../../src/ring7.cpp"],
                       cwd=WORK, env=env, check=True)
    return WORK / exe


def complete(path):
    if not path.is_file():
        return False
    with path.open("rb") as raw:
        raw.seek(max(0, path.stat().st_size-512))
        tail = raw.read()
    if not tail.endswith(b"\n"):
        return False
    last = tail.splitlines()[-1].split()
    return last == [b"E"] or (len(last) == len(STATS)+1 and last[0] == b"S")


def scan(n, jobs, exe, fresh=False, base=RESULTS):
    assert 1 <= jobs <= 3 and n in (6, 7)
    profiles = read_result("order_profiles.json.gz", base)[str(n)]["profiles"]
    data = external.profile_input(n, profiles)
    stem = f"{exe.stem}_{n}_{digest(profiles)[:16]}_"
    files = [WORK / f"{stem}{p}.txt" for p in range(len(profiles))]
    pending = [p for p, path in enumerate(files) if fresh or not complete(path)]
    print("scan", n, "pending", len(pending), "of", len(files), "stem", stem, flush=True)

    def part(ps):
        if not ps:
            return
        subprocess.run([str(exe), stem, *map(str, ps)], input=data, cwd=WORK,
                       text=True, check=True)

    with ThreadPoolExecutor(max_workers=jobs) as pool:
        list(pool.map(part, (pending[i::jobs] for i in range(jobs))))
    assert all(map(complete, files))
    return profiles, files


def theta(profile, mask):
    e, p = profile
    return min(e[i]+e[j]+p[i][j] for i, j in combinations(graphs.bits(mask), 2))


def parse(n, i, profile, path):
    e, p = profile
    w, a, b = p[0][1], e[0], e[1]
    s = sum(max(p[k][:k]) for k in range(1, n)) - w + 2*sum(e[2:])
    lo = theta(profile, (1 << n)-1)
    arms, sets, hits, sizes, headers = [], [], [], [], []
    stats = None
    with path.open(encoding="ascii") as raw:
        for line in raw:
            tag, *fields = line.split()
            z = list(map(int, fields))
            if tag == "P":
                assert not headers and z == [n, i, a, b, w, s, lo]
                headers.append(z)
            elif tag in ("L", "R"):
                ix, count, *rest = z
                assert ix == len(arms)
                bridges = rest[:count]
                assert sorted(set(bridges)) == bridges
                if tag == "L":
                    assert len(rest) == count == n-2
                    arms.append([bridges])
                else:
                    k = rest[count]
                    parts, d = rest[count+1:count+k], rest[count+k:]
                    assert len(d) == k and len(parts) == k-1 and k+count == n+1
                    assert 3 <= k <= n+1 and parts[0] < parts[-1]
                    assert sum(p.bit_count() for p in parts) == sum(parts).bit_count() >= 3
                    assert min(d) >= 0
                    arms.append([bridges, parts, d])
            elif tag == "B":
                ix, *values = z
                assert ix == len(sets) and values and len(values) == len(set(values))
                assert len({len(arms[j]) for j in values}) == 1
                sets.append(values)
                sizes.append(len(values))
            elif tag == "X":
                x, y, top, *c = z
                assert len(c) == 6 and min(c) >= 0 and c[5] > 0
                assert not any(c[n-2:5]) and c[:n-2].count(0) >= 2
                assert len(arms[sets[x][0]]) == 1 and len(arms[sets[y][0]]) == 3
                assert max(arms[sets[y][0]][2]) == top
                hits.append(z)
            elif tag == "S":
                assert len(z) == len(STATS) and not lo and stats is None
                stats = dict(zip(STATS, z))
            elif tag == "E":
                assert lo > 0 and not z and stats is None
                stats = dict.fromkeys(STATS, 0)
            else:
                raise ValueError((path, tag))
    assert headers and stats is not None
    assert len(arms) == len({tuple(map(tuple, arm)) for arm in arms})
    assert len(hits) == stats["rectangles"] == len(set(map(tuple, hits)))
    assert stats["pairs"] == sum(sizes[x]*sizes[y] for x, y, *_ in hits)
    assert set(range(len(sets))) == {s for row in hits for s in row[:2]}
    assert set(range(len(arms))) == {s for group in sets for s in group}
    return dict(base=[a, b, w, s, lo], stats=stats, arms=arms, sets=sets, hits=hits)


def expand(block):
    """Yield (tree masks, ring side, projective point) without building the product."""
    for left, right, top, *point in block["hits"]:
        for i, j in product(block["sets"][left], block["sets"][right]):
            r = block["arms"][j]
            assert max(r[2]) == top
            yield block["arms"][i][0], r, point


@lru_cache(None)
def cycle_data(groups):
    k = len(groups)+1
    terms = tuple(((i, j), sum(groups[i:j])) for i, j in combinations(range(k), 2)
                  if sum(groups[i:j]).bit_count() >= 2)
    return (k, 1, tuple((i,) for i in range(k)), terms)


def check_six(profiles, files, base=RESULTS, catalog_dir=external.CATALOG):
    """Compare the entire labelled six-leg list with its original U,F data and d."""
    from common import freeze
    from moving_join import decorated
    catalog = read_result("order5_N6_banks.json.gz", catalog_dir)
    _, levels = external.ring_input(6, profiles, catalog)
    old = read_result("ring_fibre.json.gz", base)["6"]["matches"]

    def record(p, left, right, loop, d, c):
        return (p, tuple(left), tuple(right), decorated(loop, tuple(d)), tuple(c))

    expected, actual = [], []
    for p, layer, i, j, *data in old:
        assert layer == 0
        tree, empty = levels[0][i]
        bridges, ring = levels[1][j]
        assert not empty and ring == [data[6]]
        expected.append(record(p, tree, bridges, freeze(catalog["bank"][data[6]]),
                               data[7:], data[:6]))
    for p, path in enumerate(files):
        block = parse(6, p, profiles[p], path)
        for left, (bridges, groups, d), c in expand(block):
            actual.append(record(p, left, bridges, cycle_data(tuple(groups)), d, c))
    assert len(actual) == len(set(actual)) == 6210 and sorted(actual) == sorted(expected)
    return dict(pairs=len(actual), sha256=digest(sorted(actual)))


def degenerate(base=RESULTS):
    """One-scale bubbles and triangles are classified using the old two-tree list."""
    ref = read_result("tree_fibre.json.gz", base)["7"]
    by_kind = Counter()
    for row in ref["matches"]:
        pf = ref["profiles"][row[0]]
        assert row[1:6] != row[6:11] and pf[1][0][1] == 1
        assert theta(pf, 127) == 0
        for pos in (1, 6):
            for mask in row[pos:pos+5]+[127]:
                order = theta(pf, mask)
                by_kind["bubble", order] += 1
                if mask.bit_count() == 2:
                    by_kind["triangle", order] += 1
    assert len(ref["matches"]) == 13500
    return dict(tree_pairs=len(ref["matches"]), tree_sha256=digest(ref["matches"]),
                by_kind_and_order=[[k, d, v] for (k, d), v in sorted(by_kind.items())],
                pairs=sum(by_kind.values()))


def report(profiles, blocks):
    slopes, details, ring_lengths, fractions = Counter(), Counter(), Counter(), Counter()
    totals = Counter()
    for pos, (profile, block) in enumerate(zip(profiles, blocks)):
        a, b, w, s, lo = block["base"]
        totals.update(block["stats"])
        counts = [None]*len(block["sets"])
        for x, y, top, *c in block["hits"]:
            multiplier = len(block["sets"][x])
            q = multiplier*len(block["sets"][y])
            slope = Fraction(w + 2*(a+b) + s + top, w)
            slopes[Fraction(a, w), Fraction(b, w), slope] += q
            details[pos, top, tuple(c)] += q
            fractions[w, c[-1]] += q
            if counts[y] is None:
                vals = [block["arms"][j] for j in block["sets"][y]]
                assert all(max(row[2]) == top for row in vals)
                counts[y] = Counter(len(row[2]) for row in vals)
            for k, count in counts[y].items():
                ring_lengths[k, slope] += multiplier*count
    assert sum(slopes.values()) == sum(ring_lengths.values()) == totals["pairs"]
    return dict(counts=dict(totals),
                profiles=[i for i, b in enumerate(blocks) if b["hits"]],
                slopes=[[str(a), str(b), str(s), c] for (a,b,s),c in sorted(slopes.items())],
                by_profile=[[j, t, list(f), c] for (j, t, f), c in sorted(details.items())],
                by_length=[[k, str(s), c] for (k, s), c in sorted(ring_lengths.items())],
                by_units=[[w, d, v] for (w, d), v in sorted(fractions.items())])



@lru_cache(None)
def forests(n):
    # Each entry of the tuple is a parent, the vertex itself denotes a root.
    out = []
    for parent in product(range(2, n), repeat=n-2):
        roots = []
        for i in range(2, n):
            k = i
            for _ in range(n-2):
                if parent[k-2] == k:
                    roots.append(k)
                    break
                k = parent[k-2]
        if len(roots) == n-2:
            out.append((parent, tuple(roots)))
    assert len(out) == (n-1)**(n-3)
    return out


def unprojected(profile, tree, right, point):
    """Explicit lab exchanges and a separate directed-forest test in the original columns."""
    import numpy as np
    e, lam = profile
    n = len(e)
    w = lam[0][1]
    arm, groups, d = right
    bridges = tree + arm + [(1 << n)-1]
    k = len(d)
    size = n+1+len(bridges)+k
    units = np.eye(size, dtype=np.int64)
    t, turns = units[n+1:-k], units[-k:]
    pivot = turns[d.index(max(d))]
    urows = [u-pivot for u, v in zip(turns, d) if v == max(d)]
    lengths = [theta(profile, m) for m in bridges] + d
    vlab = np.asarray(e + [w] + lengths, dtype=np.int64)
    vphys = np.asarray([0, 0] + point[:n-2] + [point[-1]*v for v in [w]+lengths],
                       dtype=np.int64)
    sources = [(m, col) for m, col in zip(bridges, t)]
    for (i, j), mask in cycle_data(tuple(groups))[-1]:
        sources.append((mask, turns[i]+turns[j]-pivot))
    choices = {}
    for i, j in combinations(range(n), 2):
        c = [x for mask, x in sources if mask >> i & 1 and mask >> j & 1]
        values = np.asarray(c) @ vlab
        choices[i, j] = choices[j, i] = [x for x, v in zip(c, values) if v == max(values)]

    def rank(rows, direction):
        matrix = np.asarray(rows, dtype=np.int64)
        assert not (matrix @ direction).any()
        r = external.rank(matrix.tolist())
        assert r == size-1
        return r

    # Independent lengths for both occurrences of a repeated bridge.
    edges = [(0, j, -units[j]) for j in range(1, n)]
    for i, j in combinations(range(n), 2):
        edges.extend((i, j, x-units[i]-units[j]) for x in choices[i, j])
    level = [[-100] * n for _ in range(n)]
    for i, j, row in edges:
        level[i][j] = level[j][i] = max(level[i][j], int(row @ vlab))
    for t0 in range(n):
        for i, j in combinations(range(n), 2):
            level[i][j] = level[j][i] = max(level[i][j], min(level[i][t0], level[t0][j]))
    assert all(level[i][j] == lam[i][j] for i, j in combinations(range(n), 2))
    edges.append((0, 1, units[n]))
    lrows = urows + [units[i] for i in range(n) if not e[i]]
    treegraph = [[] for _ in range(n)]
    for i, j, row in sorted(edges, key=lambda x: -int(x[2] @ vlab)):
        stack = [(i, -1, [])]
        while stack:
            at, prev, path = stack.pop()
            if at == j:
                lrows.extend(row-x for x in path if row @ vlab == x @ vlab)
                break
            for next_vertex, x in treegraph[at]:
                if next_vertex != prev:
                    stack.append((next_vertex, at, path+[x]))
        else:
            treegraph[i].append((j, row))
            treegraph[j].append((i, row))
    lr = rank(lrows, vlab)

    # Evaluate the positive f polynomials by retaining pair slots until the final step.
    frows = urows + [units[i] for i in range(n) if not vphys[i]]
    ids = {p: j for j, p in enumerate(combinations(range(n), 2))}
    aug = np.eye(n+1+len(ids), dtype=np.int64)
    basis = np.vstack([units[:n+1], [choices[p][0] for p in ids]])
    field = basis @ vphys
    used = set()

    def h(i, j):
        return aug[n+1+ids[min(i,j), max(i,j)]]

    def win(rows):
        mat = np.asarray(rows)
        val = mat @ field
        winners = mat[val == max(val)]
        used.update(np.nonzero(winners[:, n+1:].any(axis=0))[0])
        rows0 = winners @ basis
        frows.extend(rows0[1:]-rows0[0])
        return rows0[0]

    ca, cb = [win([aug[0]*0]+[h(mark, i)-aug[i] for i in range(2,n)])
              for mark in (0, 1)]
    roots, mixed = [], []
    for parent, end in forests(n):
        row = sum((h(i, j)-aug[j] for i, j in enumerate(parent, 2) if i != j), aug[0]*0)
        roots.append(row)
        mixed.append(row+h(0, 1))
        mixed.extend(row+h(1, i)-aug[i]+h(0, j) for i, j in enumerate(end, 2))
    det, numerator = win(roots), win(mixed)
    for pair, idx in ids.items():
        if idx in used:
            frows.extend(x-choices[pair][0] for x in choices[pair][1:])
    frows.append(numerator-det-ca-cb-units[n])
    assert (ca @ vphys, cb @ vphys) == tuple(x*point[-1] for x in e[:2])
    total = sum(max(lam[i][:i]) for i in range(1,n))-w+2*sum(e[2:])
    assert int(det @ vphys) + sum(point[:n-2]) == total*point[-1]
    return [size, lr, rank(frows, vphys)]


def witnesses(profiles, blocks):
    # One unprojected check per profile, maximum cycle order, and f point.
    out = []
    for p, block in enumerate(blocks):
        seen = set()
        for left, right, top, *point in block["hits"]:
            key = (top, tuple(point))
            if key in seen:
                continue
            seen.add(key)
            i = block["sets"][left][0]
            j = block["sets"][right][0]
            tree = block["arms"][i][0]
            ring = block["arms"][j]
            cert = unprojected(profiles[p], tree, ring, point)
            out.append([p, top, point, i, j, cert])
    return out


def compute(jobs=2, fresh=False, base=RESULTS, catalog=external.CATALOG):
    start = time.monotonic()
    exe = compiler()
    test = check_six(*scan(6, jobs, exe, fresh, base), base, catalog)
    print("six-leg reference", test, flush=True)
    profiles, files = scan(7, jobs, exe, fresh, base)
    blocks = [parse(7, i, x, files[i]) for i, x in enumerate(profiles)]
    summary = report(profiles, blocks)
    summary["witnesses"] = witnesses(profiles, blocks)
    assert len(summary["witnesses"]) == len(summary["by_profile"])
    print("seven-leg total", summary["counts"], "seconds", round(time.monotonic()-start, 2),
          flush=True)
    return dict(k=6, n=7, check_6=test, profiles=profiles, blocks=blocks,
                summary=summary, one_scale=degenerate(base))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, choices=(1, 2, 3), default=2)
    parser.add_argument("--out", type=Path, default=RESULTS)
    parser.add_argument("--fresh", action="store_true", help="Repeat even complete profile blocks.")
    opt = parser.parse_args()
    data = compute(opt.jobs, opt.fresh, opt.out)
    save_result("ring7.json.gz", data, opt.out)
    print("saved", opt.out / "ring7.json.gz", digest(data))
