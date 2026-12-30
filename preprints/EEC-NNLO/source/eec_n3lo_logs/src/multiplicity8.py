"""Overlap of the labelled f rays of two eight-leaf binary trees.

The C++ pass expands the stored rank records and uses exact Kruskal exchanges
on every simultaneous pair. The Python pass independently checks the
per-cell examples by expanding all labelled rooted forests.
"""
import argparse
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations
from pathlib import Path
import os
import subprocess
import tempfile

import numpy as np

from common import ROOT, RESULTS, digest, flint_imports, read_result, save_result
from trees8 import read_profiles
from external import profile_input
from witness5 import forests

TEMP = ROOT / ".tmp" / ".tmp_n3lo_logs" / "multiplicity8"
PAIRS = list(combinations(range(8), 2))
IDX = {p: i for i, p in enumerate(PAIRS)}


def decode(v):
    return [v >> 54 & 15, v >> 58 & 1, v >> 59, *(v >> (3*j) & 7 for j in range(18))]


@lru_cache(None)
def forest_matrices():
    D = np.zeros((7**5, 34), dtype=np.int16)
    W = np.zeros((7**6, 34), dtype=np.int16)
    for a, (parent, root, _) in enumerate(forests(6)):
        for j, k in enumerate(parent):
            if k >= 0:
                D[a, IDX[min(j, k)+2, max(j, k)+2]] += 1
                D[a, 28+k] -= 1
        W[7*a:7*a+7, :] = D[a, :]
        W[7*a, IDX[0, 1]] += 1
        for j, k in enumerate(root):
            b = 7*a+j+1
            W[b, IDX[1, j+2]] += 1
            W[b, IDX[0, k+2]] += 1
            W[b, 28+j] -= 1
    t = np.zeros((2, 7, 34), dtype=np.int16)
    for j in range(2):
        for k in range(6):
            t[j, k, IDX[j, k+2]] = 1
            t[j, k, 28+k] = -1
    return *t, D, W


def direct(masks, v1, v2, mode, slope, width=2):
    # Direct (R,T1,T2,D,W) support at the sum, without graph elimination.
    n, a, b, *z = map(sum, zip(v1, v2))
    d, c = z[:12] + [0], z[12:]
    if min(c):
        return 0, -1
    src = []
    heights = []
    for i, j in PAIRS:
        relevant = [k for k, u in enumerate([*masks, 255]) if u >> i & u >> j & 1]
        h = max(d[k] for k in relevant)
        src.append([k if k < 12 else 18 for k in relevant if d[k] == h])
        heights.append(h)
    at = np.array(heights+c, dtype=np.int64)
    tables = forest_matrices()
    values = [t @ at for t in tables]
    A, B, D, W = [int(v.max()) for v in values]
    if D != n - width - 2*(a+b) - sum(c):
        return 0, -1
    top = A == a and B == b
    bot = W == D+a+b+width
    if not (top and bot):
        return (1 if top else (2 if bot else 3)), -1
    active = [t[q == q.max(), :] for t, q in zip(tables, values)]
    basis = np.eye(20, dtype=np.int32)
    rows = [basis[12+j] for j in range(6) if not c[j]]
    transform = np.zeros((34, 20), dtype=np.int32)
    transform[28:, :] = basis[12:18, :]
    used = np.logical_or.reduce([np.any(mat[:, :28] != 0, axis=0) for mat in active])
    for i, hit in enumerate(used):
        if not hit:
            continue
        transform[i] = basis[src[i][0]]
        rows.extend(basis[j] - transform[i] for j in src[i][1:])
    grads = [mat @ transform for mat in active]
    u, v, d0, w = [mat[0] for mat in grads]
    rows.append(w-d0-u-v-basis[19])
    equations = np.vstack([rows, *(mat[1:] - mat[0] for mat in grads)])
    extra = d0 + basis[12:18].sum(axis=0) - (slope-1)*basis[19]
    if mode == 1:
        extra += 2*(u+v)
    assert not np.any(equations @ np.array([*z, 0, width]))
    assert not extra @ np.array([*z, 0, width])
    rank = lambda mat: flint_imports().fmpz_mat(mat.tolist()).rank()
    r = rank(equations)
    if rank(np.vstack([equations, extra])) > r:
        return 4, r
    if rank(np.vstack([equations, basis[18]])) > r:
        return 5, r
    return 6, r

def parse(text):
    lines = defaultdict(list)
    for s in text.splitlines():
        tag, *t = s.split()
        assert tag in ("S", "H", "C", "P", "V", "E", "A", "B", "J")
        lines[tag].append(list(map(int, t)))
    total, = lines["S"]
    assert total == [850310, 486086, 343394280, 604933920]
    summary = []
    groups = sorted({tuple(x[:2]) for x in lines["H"]})
    for mode, m in groups:
        rows = [x for x in lines["H"] if x[:2] == [mode, m]]
        nr = sum(x[4] for x in rows)
        ng = sum(x[5] for x in rows)
        hi = max(x[2] for x in rows)
        hc = max(x[3] for x in rows)
        incidence = sum(x[2]*x[4] for x in rows)
        tests = [x for x in lines["P"] if x[:2] == [mode, m]]
        buckets = Counter()
        for t in tests:
            buckets[t[2]] += t[6]
            assert t[2] in (0, 1, 4, 6)
            if t[2] == 6:
                assert [mode, m] == [2, 7] and t[4] != t[5]
                assert t[3] == (18 if 3 in t[4:6] else 17)
        if mode in (1, 2):
            for col in (4, 5):
                assert sum(x[2]*(x[2]-1)//2*x[col] for x in rows) == sum(t[col+2] for t in tests)
            assert sum(x[5] for x in lines["C"] if x[:3] == [mode, m, 2]) == buckets[4]+buckets[6]
        summary.append([mode, m, nr, ng, incidence, hi, hc, *(buckets[q] for q in (0, 1, 4, 6))])
    for mode in range(4):
        assert sum(x[4] for x in summary if x[0] == mode) == total[0]
        assert sum(x[5]*x[2] for x in lines["H"] if x[0] == mode) == total[3]
    cases = []
    for row in lines["V"]:
        mode, m, result, rank, a, b, *payload = row
        graph, u, v = payload[:12], decode(payload[12]), decode(payload[13])
        assert direct(graph, u, v, mode, m) == (result, rank)
        cases.append([row[:6], graph, u, v])
    assert len(cases) == len(lines["P"])
    assert [x[0] for x in lines["A"]] == [8, 9, 10, 11]
    for m, count, labelled, endpoints, negative, empty, nonempty, vertices, actual, *bad in lines["A"]:
        assert not any(bad) and endpoints == count
        assert 2*endpoints == negative+empty+nonempty and vertices >= nonempty
        assert vertices == sum(x[-1] for x in lines["B"] if x[0] == m)
        for col, total_pairs in ((6, count), (7, labelled)):
            assert sum(x[col] for x in lines["P"] if x[:2] == [1, m]) == total_pairs
    assert sum(x[7] for x in lines["A"]) == 146580
    assert len(lines["J"]) == len(lines["B"])
    for m, code, rank, sign, *v in lines["J"]:
        assert code == 4 and len(v) == 60
        masks, a, b, step, scale = v[:12], v[12:32], v[32:52], v[52:59], v[-1]
        delta = [sign * step[-1] * (t-s) for s, t in zip(a[:14], b[:14])] + step[:-1]
        assert scale == 64*max(1, *map(abs, delta[2:])) + 1
        ray = [scale*m, *(scale*t + dt for t, dt in zip(a, delta, strict=True))]
        assert direct(masks, ray, [0]*21, 1, m, scale) == (code, rank)
    examples = [[x[:4], x[4], x[5:17], [decode(v) for v in x[17:-1]], x[-1]] for x in lines["E"]]
    assert all(p[2] == len(v) and p[3] == bitset.bit_count() for p, _, _, v, bitset in examples)
    return dict(totals=total, summary=summary, histogram=lines["H"], common=lines["C"],
                pairs=lines["P"], checked_examples=cases, graph_examples=examples,
                tangents=lines["A"], tangent_ranks=lines["B"], tangent_examples=lines["J"])


def compute(base=RESULTS):
    p = read_profiles(8, base)
    record = read_result("trees8.json.gz", base)["8"]
    assert digest(p) == record["profiles_digest"]
    assert digest(record["matches"]) == record["match_digest"]
    TEMP.mkdir(exist_ok=True, parents=True)
    with tempfile.TemporaryDirectory(dir=TEMP) as td:
        path = Path(td) / "matches.txt"
        path.write_text("".join(" ".join(map(str, r)) + "\n" for r in record["matches"]), encoding="ascii")
        exe = Path(td) / ("counts.exe" if os.name == "nt" else "counts")
        subprocess.run([os.environ.get("CXX", "g++"), "-std=c++17", "-O3", "-o", str(exe),
                        str(ROOT / "src" / "multiplicity8.cpp")], check=True)
        s = subprocess.run([str(exe), str(path)], input=profile_input(8, p), text=True,
                           stdout=subprocess.PIPE, check=True)
    return dict(source_digest=record["match_digest"], **parse(s.stdout))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    answer = compute(args.out)
    name = "multiplicity8.json.gz"
    if args.check:
        assert digest(answer) == digest(read_result(name, args.out))
    else:
        save_result(name, answer, args.out)
    for entry in answer["summary"]:
        if entry[0] in (1, 2):
            print(entry)
    print(digest(answer))
