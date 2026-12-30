"""Small exact common faces of moving and fixed poles, §112."""
import argparse
from pathlib import Path

import numpy as np

from common import RESULTS, digest, read_result, save_result, flint_imports
from core_multi8_verify import PAIRS, INSIDE, PERMS, lab_rank, recover
from tree_mixed import faces
from multiplicity8 import forest_matrices

# m, external profile, spectator permutation, masks, c, fixed clusters, vertical column
# A cluster code C represents spectators selected by bits 0,...,5.
SEEDS = [
    [8, 15, 690, [6, 7, 24, 56, 63, 127, 10, 20, 21, 74, 95, 127],
     [1, 1, 1, 0, 0, 0], [1, 5, 7, 15, 31], 0],
    [9, 35, 530, [5, 10, 21, 42, 106, 127, 6, 7, 48, 112, 135, 143],
     [1, 1, 0, 1, 0, 1], [1, 33, 35, 43, 47], 6],
    [10, 1008, 349, [5, 10, 21, 42, 85, 213, 9, 13, 15, 48, 79, 176],
     [1, 1, 1, 0, 1, 0], [2, 3, 19, 23, 31], -1],
    [11, 1007, 712, [5, 10, 21, 42, 85, 127, 6, 9, 48, 176, 185, 191],
     [2, 1, 1, 1, 0, 0], [1, 3, 11, 15, 31], -1],
    [10, 41, 664, [6, 7, 24, 56, 63, 127, 10, 74, 144, 145, 219, 223],
     [1, 1, 1, 1, 0, 0], [], 0],
    [11, 1007, 532, [3, 12, 15, 31, 96, 224, 33, 37, 66, 103, 136, 152],
     [1, 1, 0, 2, 0, 1], [0], -1],
]


def binary(arm):
    assert len(arm) == len(set(arm)) == 6
    assert all(0 < g < 255 and g.bit_count() >= 2 for g in arm)
    family = [*arm, 255, *(1 << j for j in range(8))]
    for g in [*arm, 255]:
        assert all(g & x in (0, g, x) for x in family)
        below = [x for x in family if x != g and x & g == x]
        children = [x for x in below if all(x == y or x & y != x for y in below)]
        assert len(children) == 2 and sum(children) == g


def network(masks, d):
    # Original bridge columns, keeping both copies of a repeated mask.
    h = [-1] * 28
    src = [[] for _ in h]
    for e, g in enumerate(masks):
        for k in INSIDE[g]:
            if h[k] < d[e]:
                h[k] = d[e]
                src[k] = []
            if h[k] == d[e]:
                src[k].append(e)
    assert min(h) >= 0
    return h, src


def lab(e, d, h, src):
    z = [[0]*8 for _ in range(8)]
    for k, (i, j) in enumerate(PAIRS):
        val = h[k]-e[i]-e[j]
        z[i][j] = z[j][i] = max(-e[j], val) if i == 0 else val
    for k in range(8):
        for i, j in PAIRS:
            z[i][j] = z[j][i] = max(z[i][j], min(z[i][k], z[k][j]))
    w = z[0][1]
    S = 2*sum(e[2:])+sum(max(z[i][:i]) for i in range(1, 8))-w
    unit = np.eye(13, dtype=np.int64)
    columns = [[unit[k] for k in v] for v in src]
    null = lab_rank(e, z, d, h, columns, [])
    return [w, e[0], e[1], S], z, null


def shape(c, d, h, src):
    # The complete directed forest support is evaluated here even for w = 0.
    assert min(c) == 0
    (a, b, Q, V), gradients, used, gram = faces(tuple(h), tuple(c))
    w = V-Q-a-b
    unit = np.eye(20, dtype=np.int64)
    sub = np.zeros((34, 20), dtype=np.int64)
    sub[28:] = unit[12:18]
    eq = [unit[12+i] for i in range(6) if c[i] == 0]
    for k in used:
        cols = [i if i < 12 else 18 for i in src[k]]
        sub[k] = unit[cols[0]]
        eq.extend(unit[i]-sub[k] for i in cols[1:])
    eq.extend(gram @ sub)
    ga, gb, gq, gv = gradients @ sub
    eq.append(gv-ga-gb-gq-unit[19])
    A = np.stack(eq)
    assert not (A @ np.asarray(d[:12]+c+[d[12], w])).any()
    return [w, a, b, Q+sum(c)], 20-flint_imports().fmpz_mat(A.tolist()).rank()


def first_layer(c, h, src):
    # With the pure angular ray added, only the D*T1*T2 layer wins.
    unit = np.eye(20, dtype=np.int64)
    sub = np.zeros((34, 20), dtype=np.int64)
    sub[28:] = unit[12:18]
    eq = [unit[12+i] for i, t in enumerate(c) if t == 0]
    for mat in forest_matrices()[:3]:
        val = mat @ np.asarray(h+c)
        win = mat[val == val.max()]
        for k in np.flatnonzero(np.any(win[:, :28] != 0, axis=0)):
            cols = [i if i < 12 else 18 for i in src[k]]
            sub[k] = unit[cols[0]]
            eq.extend(unit[l]-sub[k] for l in cols[1:])
        ties = (win-win[0]).astype(np.int64)
        eq.extend((ties.T @ ties) @ sub)
    return flint_imports().fmpz_mat(np.stack(eq).tolist()).rank()



def add(vectors):
    return list(map(sum, zip(*vectors, strict=True)))


def certificate(profiles, seed):
    m, pid, perm, arms, c, codes, vert = seed
    binary(arms[:6])
    binary(arms[6:])
    masks = arms+[255]
    case = [None, None, None, None, masks, []]
    e, lam, S, d, *_ = recover(profiles[pid], case, perm, [])
    assert S == m-3 and e[0]+e[1] == lam[0][1] == 1
    axes = [["moving", e, d, c, [1, e[0], e[1], S]]]
    for C in codes:
        K = 3 | C << 2
        f = [int(g & K == g) for g in masks]
        u = [C >> k & 1 for k in range(6)]
        axes.append(["fixed", [0]*8, f, u, [1, 0, 0, sum(u)]])
    if vert >= 0:
        g = d.copy()
        g[vert] -= 1
        assert g[vert] >= 0
        axes.append(["vertical", e, g, c, [0, e[0], e[1], S]])
    for columns in ((1, 2), (2, 3)):
        rows = [t[columns[0]]+t[columns[1]]+[t[4][0]] for t in axes]
        assert flint_imports().fmpz_mat(rows).rank() == len(axes)

    checks = []
    for subset in range(1, 1 << len(axes)):
        block = [x for i, x in enumerate(axes) if subset >> i & 1]
        a, b, u, target = (add(col) for col in list(zip(*block))[1:])
        h, src = network(masks, b)
        left, z, r1 = lab(a, b, h, src)
        right, r2 = shape(u, b, h, src)
        assert left == right == target, (m, subset, left, right, target)
        assert r1 == r2 == len(block), (m, subset, r1, r2)
        if subset == 1:
            assert z == lam
        if len(block) == 1 and block[0][0] == "fixed":
            active = [1, 1]+u
            assert z == [[int(i != j and active[i] and active[j]) for j in range(8)] for i in range(8)]
        checks.append([subset, *target, 22-r1, 20-r2])
    pure = []
    if m <= 10 and len(codes) == 5:
        # Add w=1, all other components zero, to a subset of the six
        # positive axes. This does not add the vertical direction.
        for subset in range(64):
            block = [x for i, x in enumerate(axes[:6]) if subset >> i & 1]
            if subset:
                a, b, u = (add(col) for col in list(zip(*block))[1:4])
            else:
                a, b, u = [0]*8, [0]*13, [0]*6
            h, src = network(masks, b)
            values, z, r = lab(a, b, h, src)
            assert r == len(block)
            # Dropping the T / (dummy + D) equality releases the w column.
            lab_r = 22-r-1
            f_r = first_layer(u, h, src)
            assert 20-f_r == 22-lab_r == 1+len(block)
            assert values[0] == len(block)
            pure.append([subset, values[0]+1, lab_r, f_r])
    return dict(seed=seed, mapping=list(PERMS[perm]), axes=axes, checks=checks, pure=pure)


def compute(base=RESULTS):
    profiles = read_result("profiles8.json.gz", base)["8"]["profiles"]
    records = [certificate(profiles, x) for x in SEEDS]
    assert [len(x["checks"]) for x in records] == [127, 127, 63, 63, 3, 3]
    assert [len(x["pure"]) for x in records] == [64, 64, 64, 0, 0, 0]
    return dict(source_digest=digest(profiles),
                check_columns=["subset", "w", "alpha", "beta", "S", "lab_rank", "shape_rank"],
                pure_columns=["subset", "w", "lab_rank", "angle_rank"],
                records=records)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", type=Path, default=RESULTS)
    parser.add_argument("--out", type=Path, default=RESULTS)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    data = compute(args.base)
    name = "tree_fixed.json.gz"
    if args.check:
        assert digest(data) == digest(read_result(name, args.out))
    else:
        save_result(name, data, args.out)
    print("subsets", sum(len(t["checks"]) for t in data["records"]))
    print("with pure angle", sum(len(t["pure"]) for t in data["records"]))
    print("digest", digest(data))

