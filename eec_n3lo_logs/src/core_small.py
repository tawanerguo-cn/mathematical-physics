"""Native share rays of five- and six-particle cuts in the third flavour layer."""

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
from itertools import combinations, permutations
from math import gcd
import os
from pathlib import Path
import subprocess
import sys

from common import ROOT, RESULTS, digest, flint_imports, read_result, save_result
from flavour_core import sides
from graphs import sep, shape
from loops3 import chart

WORK = ROOT / ".tmp" / ".tmp_n3lo_logs" / "core_small"


def complement_code(subset, image):
    return sum(1 << image[i] for i in subset)


@lru_cache(None)
def mask_map(order):
    return tuple(
        sum(1 << j for j, i in enumerate(order) if s >> i & 1)
        for s in range(1 << len(order))
    )


def audit_side(side, record, blocks):
    """Compare the block product with all edge deletions in the physical side."""
    from itertools import product

    root, vertices, edges, ports = side
    rank = len(edges) + 1 - vertices.bit_count()
    tree, pairs = set(), set()
    for lo in combinations(range(len(edges)), rank):
        if not sep(side, lo):
            tree.add(sum(1 << i for i in lo))
    for lo in combinations(range(len(edges)), rank + 1):
        t = sep(side, lo)
        if len(t) == 1 and t[0].bit_count() >= 2:
            pairs.add((sum(1 << i for i in lo), t[0]))
    factors, cuts = [], []
    for labels, (m, l, ts, fs) in zip(record, blocks, strict=True):
        image = [edges.index(t) for t in labels]
        factors.append([complement_code(t, image) for t in ts])
        cuts.append([(complement_code(t, image), mask) for t, mask in fs])
    assert tree == {sum(q) for q in product(*factors)}
    direct = set()
    for i in range(len(edges)):
        x = sep(side, (i,))
        if x:
            (mask,) = x
            direct.update((t | (1 << i), mask) for t in tree)
    for i, ff in enumerate(cuts):
        for other in product(*factors[:i], *factors[i + 1:]):
            direct.update((sum(other) | z, mask) for z, mask in ff)
    assert direct == pairs


def decompose(ab, bank):
    """Only explicit edge permutations are used to transport the supports."""
    import networkx as nx

    bridges, loops = [], []
    offset = 0
    for side in ab:
        record = []
        _, blocks = shape(side, record)
        audit_side(side, record, blocks)
        edges = side[2]
        for i in range(len(edges)):
            mask = sep(side, {i})
            if mask:
                (mask,) = mask
                assert 2 <= mask.bit_count() < len(side[3])
                bridges.append((mask, offset + i))
        for (m, l, trees, forests), labels in zip(blocks, record, strict=True):
            g = nx.Graph(labels)
            assert len(g.edges) == m == len(set(labels))
            for old in bank:
                if nx.is_isomorphic(g, old):
                    break
            else:
                old = g
                bank.append(old)
            target = {frozenset(e): j for j, e in enumerate(old.edges)}
            variants = []
            for h in nx.isomorphism.GraphMatcher(g, old).isomorphisms_iter():
                perm = tuple(target[frozenset((h[i], h[j]))] for i, j in labels)
                assert sorted(perm) == list(range(m))
                image = tuple(offset + edges.index(labels[perm.index(i)]) for i in range(m))
                tree = tuple(sorted(complement_code(t, perm) for t in trees))
                fs = tuple(sorted((complement_code(f, perm), mask) for f, mask in forests))
                variants.append((m, l, tree, fs, image))
            assert variants
            loops.append(variants)
        offset += len(edges)
    return bridges, loops


def config(ab, parts, order):
    mp = mask_map(order)
    bridges, loops = parts
    b = sorted((mp[mask], i) for mask, i in bridges)
    L = []
    for block in loops:
        L.append(
            min(
                (m, l, t, tuple((code, mp[mask]) for code, mask in ff), image)
                for m, l, t, ff, image in block
            )
        )
    L.sort()
    edge = tuple(i for mask, i in b) + sum((e[-1] for e in L), ())
    assert sorted(edge) == list(range(sum(len(s[2]) for s in ab)))
    return (len(order), tuple(mask for mask, i in b), tuple(e[:-1] for e in L)), edge


def assignments(data):
    # 5 uses (p1,p2,j,a,b). 6 uses (p1,p2,a,b,j,k).
    bank = []
    configs, shapes = defaultdict(list), {}
    for i, row in enumerate(data["cuts"]):
        n = row["N"]
        if n not in (5, 6):
            continue
        assert row["k0"] >= 7
        ab = sides(data, row)
        parts = decompose(ab, bank)
        shapes[i] = ab
        for p in permutations(range(n)):
            if p[0] > p[1] or (p[3] > p[4] if n == 5 else p[2] > p[3]):
                continue
            key, image = config(ab, parts, p)
            configs[key].append((i, p, image))
    return configs, shapes


def serialize(keys):
    out = []

    def add(*row):
        out.append(" ".join(map(str, row)))

    for k in range(5):
        size, (a, b, w, t, q), _, caps = chart(k)
        add(size, *w, *t, *q)
        for m in range(32):
            f = caps.get(m, ())
            add(len(f), *(x for v in f for x in v))
    for i, (n, b, blocks) in enumerate(keys):
        add(i, n, len(b), *b, len(blocks))
        for m, l, tree, fs in blocks:
            add(m, l, len(tree), *tree, len(fs), *(e for row in fs for e in row))
    return "\n".join(out) + "\n"


def build():
    WORK.mkdir(parents=True, exist_ok=True)
    cpp = ROOT / "src" / "core_small.cpp"
    exe = WORK / ("core_small.exe" if sys.platform == "win32" else "core_small")
    headers = [cpp.with_name("theta6_" + s + ".hpp") for s in ("fan", "family")]
    if not exe.is_file() or exe.stat().st_mtime_ns < max(
        f.stat().st_mtime_ns for f in [cpp, *headers]
    ):
        subprocess.run(
            [os.environ.get("CXX", "g++"), "-O3", "-std=c++17", "-o", exe.name,
             os.path.relpath(cpp, WORK)],
            cwd=WORK,
            env=dict(os.environ, TEMP=str(WORK), TMP=str(WORK), TMPDIR=str(WORK)),
            check=True,
        )
    return exe



@lru_cache(None)
def face_table(n):
    import numpy as np
    from ring7 import forests

    ij = tuple(combinations(range(n), 2))
    size = len(ij) + n - 2
    e = np.eye(size, dtype=np.int64)
    h = lambda i, j: e[ij.index((min(i, j), max(i, j)))]
    c = lambda i: e[len(ij) + i - 2]
    ground = e[0] * 0
    marks = [np.vstack([ground, *(h(q, i) - c(i) for i in range(2, n))]) for q in range(2)]
    D, W = [], []
    for parent, root in forests(n):
        a = ground.copy()
        for i, j in enumerate(parent, 2):
            if i != j:
                a += h(i, j) - c(j)
        D.append(a)
        W.append(a + h(0, 1))
        for i, j in enumerate(root, 2):
            W.append(a + h(1, i) - c(i) + h(0, j))
    return ij, [*marks, np.vstack(D), np.vstack(W)]


@lru_cache(maxsize=50000)
def faces(n, growth, c):
    import numpy as np

    pairs, tables = face_table(n)
    vals = np.asarray((*[v or 0 for v in growth], *c), dtype=np.int64)
    absent = [j for j, g in enumerate(growth) if g is None]
    found, rows, used = [], [], set()
    for table in tables:
        if absent:
            table = table[~table[:, absent].any(axis=1)]
        if len(table) == 0:
            return None
        value = table @ vals
        found.append(int(value.max()))
        active = table[value == value.max()]
        used.update(int(j) for j in np.flatnonzero(active[:, :len(pairs)].any(axis=0)))
        if len(active) > 1:
            rows.extend(active[1:] - active[0])
    return tuple(found), tuple(sorted(used)), np.asarray(rows, dtype=np.int64).reshape(-1, len(vals))


@lru_cache(None)
def contributions(key):
    import numpy as np

    n, bridges, blocks = key
    pairs, _ = face_table(n)
    u = {(1 << i) | (1 << j): k for k, (i, j) in enumerate(pairs)}
    q = {m: [k for t, k in u.items() if m & t == t] for m in range(1 << n)}
    M = len(bridges) + sum(b[0] for b in blocks)
    e = np.eye(M, dtype=np.int64)
    offset = len(bridges)
    groups = []
    for m, l, tree, ff in blocks:
        def expand(code):
            return [int((code >> i) & 1) for i in range(m)]

        R = e[offset : offset + m]
        U = np.asarray([expand(s) for s in tree], dtype=np.int64) @ R
        F = np.asarray([expand(s) for s, k in ff], dtype=np.int64) @ R
        groups.append((U, F, [k for s, k in ff]))
        offset += m
    return q, e, groups


def physical(key, ray, evidence=None):
    """All equal maximizers of the raw U, R, T, D and W polynomials."""
    import numpy as np

    n, bridges, blocks = key
    a, b, w, Q = ray[:4]
    c, d = ray[4 : n + 2], ray[n + 2 :]
    assert min(c) == 0 and w > 0 and a + b > 0 and min(d) >= 0
    q, eye, groups = contributions(key)
    p = n * (n - 1) // 2
    candidates = [[] for _ in range(p)]
    for i, mask in enumerate(bridges):
        for j in q[mask]:
            candidates[j].append((d[i], eye[i]))
    ties = []
    U_total = 0
    for U, F, masks in groups:
        v = U @ d
        peak = v.max()
        U_total += int(peak)
        top = U[v == peak]
        ties.extend(top[1:] - top[0])
        for v, row, mask in zip(F @ d - peak, F - top[0], masks):
            for j in q[mask]:
                candidates[j].append((int(v), row))
    growth = tuple(max((v for v, row in src), default=None) for src in candidates)
    answer = faces(n, growth, c)
    if evidence is not None:
        evidence["actual"] = answer[0] if answer is not None else None
    if answer is None or answer[0] != (a, b, Q, Q + a + b + w):
        return "growth", None
    _, used, summary = answer
    coef = np.zeros((p, len(d)), dtype=np.int64)
    for j in used:
        same = [row for v, row in candidates[j] if v == growth[j]]
        coef[j] = same[0]
        ties.extend(row - same[0] for row in same[1:])
    # The zeros of c fix the common normalization. w has a pivot at the angular tie.
    fixed = np.eye(len(c), dtype=np.int64)[np.asarray(c) == 0]
    raw = np.vstack([
        np.column_stack([summary[:, :p] @ coef, summary[:, p:]]),
        np.pad(np.asarray(ties, dtype=np.int64).reshape(-1, len(d)), ((0, 0), (0, len(c)))),
        np.pad(fixed, ((0, 0), (len(d), 0))),
    ])
    assert not np.any(raw @ (*d, *c))
    rank = flint_imports().fmpz_mat(raw.tolist()).rank()
    if evidence is not None:
        evidence["columns"] = int(raw.shape[1])
        evidence["rank"] = int(rank)
    if rank != len(d) + len(c) - 1:
        return "rank", None
    return "native", w + 2 * (a + b) + Q + sum(c) + U_total



def control(n):
    """Two separate positive controls on a theta block. The six-leg one is §59."""
    edges = ((0, 2), (2, 3), (3, 1), (0, 4), (4, 1), (0, 5), (5, 1))
    if n == 6:
        ports = (4, 5, 4, 2, 4, 5)
        bridges = (21, 17, 34, 51, 3, 48, 12)
        ray = (1, 0, 1, 1, 0, 0, 2, 1, 1, 3, 1, 1, 2, 2, 0)
    else:
        ports = (4, 5, 5, 2, 4)
        bridges = (17, 6, 5, 7, 24)
        ray = (1, 0, 1, 0, 1, 0, 0, 1, 1, 2, 1, 0)
    ray += (2, 1, 0, 2, 1, 2, 1)
    (m, l, tree, ff), = shape((3, 63, edges, ports))[1]
    code = lambda s: sum(1 << j for j in s)
    block = m, l, tuple(map(code, tree)), tuple((code(f), s) for f, s in ff)
    return (n, bridges, (block,)), ray


def check_controls(exe):
    answer = {}
    for n in (5, 6):
        key, ray = control(n)
        text = subprocess.run(
            [exe], input=serialize([key]), stdout=subprocess.PIPE, check=True, text=True
        ).stdout
        points = defaultdict(list)
        for line in text.splitlines():
            if line.startswith("R "):
                i, family, *d = map(int, line.split()[1:])
                assert i == 0
                points[tuple(d)].append(family)
        status = {d: physical(key, d) for d in points}
        m = 8 if n == 5 else 11
        assert status.get(ray) == ("native", m)
        assert [d for d, (s, _) in status.items() if s == "native"] == [ray]
        answer[str(n)] = {
            "ray": list(ray),
            "slope": m,
            "families": points[ray],
            "stages": dict(Counter(a for a, _ in status.values())),
        }
    return answer


def unpack(lines, keys):
    rays = defaultdict(set)
    counts = {}
    for row in lines:
        flag, *values = row.split()
        i, *entries = map(int, values)
        n, bridges, blocks = keys[i]
        if flag == "R":
            family, *point = entries
            assert n + 2 + len(bridges) + sum(b[0] for b in blocks) == len(point)
            g = gcd(*point)
            assert g > 0
            rays[i].add(tuple(v // g for v in point))
        else:
            assert flag == "S" and i not in counts and len(entries) == 7
            assert entries[0] == (5 if n == 5 else 33)
            counts[i] = entries
    assert sorted(counts) == list(range(len(keys)))
    return counts, rays


def restore(n, entry, point, mu):
    cut, p, order = entry
    a, b, w, Q = point[:4]
    c, d = point[4 : n + 2], point[n + 2 :]
    dc = tuple(c[p.index(j) - 2] for j in range(n) if j not in p[:2])
    dd = tuple(d[order.index(j)] for j in range(len(d)))
    return cut, p[0], p[1], a, b, w, mu, Q, dc, dd


FIELDS = (
    "families", "processed", "walls", "last_rays", "peak", "moving", "nonnegative",
    "distinct", "growth_failed", "rank_failed", "native",
)


def collect(data, configs, shapes, counts, rays, controls):
    keys = sorted(configs)
    stats = defaultdict(Counter)
    rows = []
    candidates = []
    records = set()
    pairs = set()
    for i, key in enumerate(keys):
        n, bridges, blocks = key
        kind = str(n) + "_" + "".join(str(k) for k in sorted(b[1] for b in blocks))
        cases = configs[key]
        counter = stats[kind]
        counter["keys"] += 1
        counter["labelled"] += len(cases)
        tests = Counter()
        for point in sorted(rays[i]):
            evidence = {}
            flag, mu = physical(key, point, evidence)
            tests[flag] += 1
            if flag == "growth" and evidence["actual"] is not None:
                a, b, q, v = evidence["actual"]
                w = v - a - b - q
                if a + b > 0 and w > 0:
                    rechecked = a, b, w, q, *point[4:]
                    status, _ = physical(key, rechecked, evidence)
                    assert status == "rank"
            candidates.append([i, point, evidence])
            if flag == "native":
                for entry in cases:
                    records.add(restore(n, entry, point, mu))
        assert 0 <= len(rays[i]) <= counts[i][-1] <= counts[i][-2]
        values = counts[i] + [len(rays[i]), tests["growth"], tests["rank"], tests["native"]]
        rows.append([kind, len(cases), *values])
        for field, x in zip(FIELDS, values, strict=True):
            if field == "peak":
                counter[field] = max(counter[field], x)
            else:
                counter[field] += x
        for cut, perm, edges in cases:
            pairs.add((cut, perm[0], perm[1]))
    expected = {
        (i, s, t)
        for i in shapes for s, t in combinations(range(data["cuts"][i]["N"]), 2)
    }
    assert pairs == expected
    assert len(shapes) == 312 and len(pairs) == 4430
    for i in shapes:
        row = data["cuts"][i]
        k = str(row["N"]) + "_" + "".join(
            map(str, sorted(v for side in row["block_ranks"] for v in side))
        )
        stats[k]["unmarked"] += 1
        stats[k]["pairs"] += row["N"] * (row["N"] - 1) // 2
    return {
        "catalogue": digest(data),
        "keys": digest(keys),
        "map": digest([configs[key] for key in keys]),
        "controls": controls,
        "statistics": {k: dict(v) for k, v in stats.items()},
        "columns": ["kind", "labelled", *FIELDS],
        "by_key": rows,
        "candidates": candidates,
        "record_columns": ["cut", "first", "second", "alpha", "beta", "w", "m_times_w",
                           "Q", "spectator_c", "left_then_right_d"],
        "records": sorted(records),
    }


def compute(base=RESULTS, jobs=2):
    assert 1 <= jobs <= 4
    data = read_result("flavour_core.json.gz", base)
    exe = build()
    controls = check_controls(exe)
    configs, shapes = assignments(data)
    keys = sorted(configs)

    def run(lo):
        chunk = keys[lo : lo + 100]
        raw = subprocess.run(
            [exe], input=serialize(chunk), stdout=subprocess.PIPE, text=True, check=True
        ).stdout
        return lo, unpack(raw.splitlines(), chunk)

    counts, rays = {}, defaultdict(set)
    with ThreadPoolExecutor(max_workers=jobs) as workers:
        for lo, (t, r) in workers.map(run, range(0, len(keys), 100)):
            counts.update((lo + i, v) for i, v in t.items())
            rays.update((lo + i, q) for i, q in r.items())
    assert sorted(counts) == list(range(len(keys)))
    return collect(data, configs, shapes, counts, rays, controls)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", type=Path, default=RESULTS)
    parser.add_argument("--out", type=Path, default=RESULTS)
    parser.add_argument("--jobs", type=int, default=2)
    options = parser.parse_args()
    result = compute(options.base, options.jobs)
    save_result("core_small.json.gz", result, options.out)
    print(result["statistics"])
    print("physical moving rays", len(result["records"]))
