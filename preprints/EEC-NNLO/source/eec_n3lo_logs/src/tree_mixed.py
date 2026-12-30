"""Mixed-slope collisions of the labelled eight-particle tree pairs in §106b."""
import argparse
from collections import Counter, defaultdict
from pathlib import Path
from functools import lru_cache
import os
import subprocess

import numpy as np

from common import ROOT, RESULTS, digest, read_result, save_result, flint_imports
from external import profile_input
from trees8 import read_profiles
from multiplicity8 import decode, forest_matrices, PAIRS

WORK = ROOT / ".tmp" / ".tmp_n3lo_logs" / "tree_mixed"
SRC = ROOT / "src"


def build():
    # Reuse the standalone enumerator up to its first task-specific comparison.
    shared = (SRC / "multiplicity8.cpp").read_text(encoding="utf-8")
    prefix, delim, _ = shared.partition("void compare_pairs(")
    assert delim and '#include "multiplicity8_tangent.hpp"' in prefix
    source = prefix + "\n" + (SRC / "tree_mixed.cpp").read_text(encoding="utf-8")
    compiler = os.environ.get("CXX", "g++")
    requires = [compiler, source, *((SRC / name).read_text(encoding="utf-8")
                                    for name in ("recover_pairs.cpp", "grounded.cpp",
                                                 "multiplicity8_tangent.hpp"))]
    WORK.mkdir(parents=True, exist_ok=True)
    exe = WORK / (digest(requires)[:16] + (".exe" if os.name == "nt" else ""))
    if not exe.is_file():
        env = dict(os.environ, TEMP=".", TMP=".", TMPDIR=".")
        cmd = [compiler, "-std=c++17", "-O3", "-I../../../src", "-x", "c++", "-", "-o", exe.name]
        subprocess.run(cmd, cwd=WORK, input=source.encode("utf-8"), env=env, check=True)
    return exe


def raw(base=RESULTS):
    profiles = read_profiles(8, base)
    rec = read_result("trees8.json.gz", base)["8"]
    assert digest(profiles) == rec["profiles_digest"]
    assert digest(rec["matches"]) == rec["match_digest"]
    s = profile_input(8, profiles) + "".join(" ".join(map(str, r))+"\n" for r in rec["matches"])
    text = subprocess.run([str(build())], input=s, text=True,
                          stdout=subprocess.PIPE, check=True).stdout
    rows = defaultdict(list)
    for line in text.splitlines():
        k, *t = line.split()
        assert k in ("C", "F", "T", "P", "D")
        rows[k].append(list(map(int, t)))
    return rec["match_digest"], rows


@lru_cache(maxsize=256)
def faces(h, c):
    """Expand the original 7^5 forests and 7^6 direct and mixed W terms."""
    at = np.asarray(h+c, dtype=np.int64)
    values = []
    winners = []
    used = np.zeros(28, dtype=bool)
    G = np.zeros((34, 34), dtype=np.int64)
    for mat in forest_matrices():
        heights = mat @ at
        top = int(heights.max())
        first = mat[heights == top].astype(np.int64)
        values.append(top)
        winners.append(first[0])
        used |= np.any(first[:, :28] != 0, axis=0)
        ties = first-first[0]
        G += ties.T @ ties
    return values, np.stack(winners), np.flatnonzero(used), G


def direct(masks, x, y, step=None):
    """Independent dimension of the face and of its projection, over Q."""
    if step is None:
        current = [u+v for u, v in zip(x, y, strict=True)]
        width = 2
    else:
        sign, vertex, width = step
        delta = [sign*vertex[-1]*(v-u) for u, v in zip(x[:15], y[:15], strict=True)]
        delta += vertex[:6]
        assert width == 64*max(1, *map(abs, delta[3:]))+1
        current = [width*u+v for u, v in zip(x, delta, strict=True)]
    mu, a, b, *z = current
    d, c = z[:12]+[0], z[12:]
    if min(c):
        assert step is None
        return 0, 0
    src, h = [], []
    for i, j in PAIRS:
        cols = [k for k, g in enumerate([*masks, 255]) if g >> i & g >> j & 1]
        top = max(d[k] for k in cols)
        src.append([k if k < 12 else 18 for k in cols if d[k] == top])
        h.append(top)
    scores, grads, active, G = faces(tuple(h), tuple(c))
    if scores != [a, b, mu-width-2*(a+b)-sum(c), mu-a-b-sum(c)]:
        assert step is None
        return 0, 0
    u = np.eye(20, dtype=np.int64)
    eq = [u[j+12] for j in range(6) if c[j] == 0]
    sub = np.zeros((34, 20), dtype=np.int64)
    sub[28:, :] = u[12:18]
    for k in active:
        sub[k] = u[src[k][0]]
        eq.extend(u[j]-sub[k] for j in src[k][1:])
    ga, gb, gq, gv = grads @ sub
    eq.extend(G @ sub)
    eq.append(gv-gq-ga-gb-u[19])
    M = np.stack(eq)
    assert not (M @ np.asarray([*x[3:], 0, 1])).any()
    assert not (M @ np.asarray([*z, 0, width])).any()
    # P maps to (w,d,d_all,alpha,beta,mu), with all 13 independent bridge columns.
    P = np.vstack((u[19], u[:12], u[18], ga, gb,
                   u[19]+2*(ga+gb)+gq+u[12:18].sum(axis=0)))
    assert (P @ np.asarray([*z, 0, width])).tolist() == [width, *d, a, b, mu]
    rank = lambda A: flint_imports().fmpz_mat(A.tolist()).rank()
    r = rank(M)
    projected = rank(np.vstack((M, P)))-r
    assert 2 <= projected <= 20-r
    return 20-r, int(projected == 2)


def compute(base=RESULTS):
    source, rows = raw(base)
    counts = {tuple(t[:3]): t[3:] for t in rows["C"]}
    assert len(counts) == 14
    checks, face_rows, trial_rows = Counter(), [], []
    for row in rows["F"]:
        g = tuple(row[:3])
        common, dim, inside, flags, count, labelled = row[3:9]
        assert len(row) == 23 and bool(dim) == bool(common)
        x, y = map(decode, row[-2:])
        masks = row[9:21]
        assert (x[0], y[0]) == g[:2]
        assert x[1]+x[2] == 1 and y[1]+y[2] == g[2] and x[1:3] != y[1:3]
        assert direct(masks, x, y) == (dim, inside)
        assert flags == 3*inside
        if inside:
            assert (g, dim, count, labelled) == ((9, 11, 2), 2, 11358, 8164800)
        checks[g, "pairs"] += count
        checks[g, "labelled"] += labelled
        checks[g, "common"] += count*common
        checks[g, "plane"] += count*inside
        face_rows.append([row[:9], masks, x, y])
    for row in rows["P"]:
        g = tuple(row[:3])
        side, sign, dim, hit, count = row[3:8]
        masks = row[8:20]
        x, y = map(decode, row[20:22])
        vertex = row[22:29]
        scale = row[29]
        assert (x[0], y[0]) == g[:2] and vertex[-1] > 0
        assert side == 0 and sign == 1 and hit == 0
        assert direct(masks, x, y, (sign, vertex, scale)) == (dim, hit)
        checks[g, "directions"] += count
        trial_rows.append([row[:8], masks, x, y, vertex, scale])
    summary = []
    for row in rows["T"]:
        g = tuple(row[:3])
        ends, constant, empty, positive, vertices, *rest = row[3:]
        assert not any(rest) and constant == ends == empty+positive
        assert vertices == checks[g, "directions"]
        total, labelled = counts[g]
        assert total == checks[g, "pairs"] == ends+checks[g, "plane"]
        assert labelled == checks[g, "labelled"]
        summary.append([*g, total, labelled, checks[g, "common"], checks[g, "plane"],
                        ends, empty, positive, vertices])
    assert len(summary) == len(counts) and sum(t[6] for t in summary) == 11358
    assert sum(t[8] for t in rows["D"]) == 11358
    assert sum(t[9] for t in rows["D"]) == 8164800
    return dict(source_digest=source,
                columns=["first_m", "second_m", "second_mark_count", "pairs", "labelled_pairs",
                         "common_shape", "plane", "tested", "empty", "touching", "vertices"],
                summary=summary, face_cases=face_rows, vertex_cases=trial_rows,
                tangent_counts=rows["T"], differences=rows["D"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", type=Path, default=RESULTS)
    parser.add_argument("--out", type=Path, default=RESULTS)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    out = compute(args.base)
    name = "tree_mixed.json.gz"
    if args.check:
        assert digest(out) == digest(read_result(name, args.out))
    else:
        save_result(name, out, args.out)
    print("pairs and endpoint checks", *out["summary"], sep="\n")
    for kind in (1, 2):
        print("single or double", kind, [sum(x) for x in zip(*(v[3:] for v in out["summary"] if v[2] == kind))])
    print("cases", len(out["face_cases"]), len(out["vertex_cases"]))
    print("digest", digest(out))


