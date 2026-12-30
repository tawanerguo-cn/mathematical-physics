"""Positive angular Mellin rays and their common faces.

Cayley lifting generates a superset. Rank, shifts and the minimal common
faces are evaluated on the original supports. See 02_geometry.md.
"""

import ctypes as c, sys
from collections import defaultdict
from itertools import combinations
from functools import reduce, lru_cache
from math import prod, gcd
import numpy as np
from common import ROOT, flint_imports

flint = flint_imports()
fmpz_mat, fmpz_mpoly_ctx = flint.fmpz_mat, flint.fmpz_mpoly_ctx


def rank_minor(A):
    B = fmpz_mat(A.tolist()).transpose()
    H, den, rank = B.rref()
    assert rank == A.shape[1], (rank, A.shape)
    ids = []
    i = 0
    for j in range(rank):
        while not H[j, i]:
            i += 1
        ids.append(i)
        i += 1
    C = fmpz_mat(A[ids].tolist())
    inv = C.inv()
    det = abs(C.det())
    V = []
    for j in range(rank):
        v = [int(inv[i, j] * det) for i in range(rank)]
        g = reduce(gcd, v)
        V.append([x // g for x in v])
    return ids, np.array(V, dtype=np.int64)


@lru_cache(None)
def library():
    p = ROOT / "build" / ("dd24.dll" if sys.platform == "win32" else "dd24.so")
    fn = c.CDLL(str(p)).eecdd
    fn.argtypes = [c.c_int] * 2 + [c.c_void_p] * 4 + [c.c_int, c.c_void_p, c.c_int]
    fn.restype = c.c_int
    return fn


def dd(A, stats=None, mode=1):
    ids, V = rank_minor(A)
    assert abs(A).max() < 10000 and abs(V).max() < 1_000_000
    cA, cV, I = [np.ascontiguousarray(u, dtype=np.int32) for u in (A, V, ids)]
    dst = np.empty((11000, A.shape[1]), dtype=np.int32)
    stat = np.empty(2, dtype=np.int32)
    m = library()(
        *A.shape, *(u.ctypes.data for u in (cA, cV, I, dst)), len(dst), stat.ctypes.data, mode
    )
    if m < 0:
        raise ArithmeticError("v20dd", m)
    R = dst[:m].astype(np.int64)
    assert (A @ R.T).min() >= 0
    if stats is not None:
        stats.append([m, *map(int, stat)])
    return R


def fan(supp, positive=()):
    n = supp[0].shape[1]
    parts = [p for p in supp if len(p) > 1]
    s = len(parts)
    eye = np.eye(s, dtype=np.int64)
    mats = [np.column_stack([p, np.tile(eye[i], (len(p), 1))]) for i, p in enumerate(parts)]
    if positive:
        mats += [np.eye(n + s, dtype=np.int64)[[i % n for i in positive]]]
    A = np.vstack(mats)
    for mode in (13, 3, 1, 0, 2, 4):
        try:
            stat = []
            V = dd(A, stat, mode)
            break
        except ArithmeticError as e:
            err = e
    else:
        raise err
    R = [tuple(map(int, r[:n])) for r in V if any(r[:n])]
    assert len(R) == len(set(R)) and all(reduce(gcd, t) == 1 for t in R)
    return np.array(sorted(R), dtype=np.int64), stat[0]


def det(m):
    if len(m) == 1:
        return m[0][0]
    return sum(
        (-1) ** j * t * det([a[:j] + a[j + 1 :] for a in m[1:]]) for j, t in enumerate(m[0]) if t
    )


def mat(P):
    assert all(len(p) > 0 and all(c > 0 for c in p.coeffs()) for p in P)
    return [np.asarray([tuple(map(int, e)) for e, c in p.terms() if c], dtype=np.int64) for p in P]


def grp(n, key):
    e, p, L = key
    masks = set(e)
    for N, l, u, f in L:
        masks.update(v for a, v in f)
    groups = {}
    for i in range(2, n):
        lead = tuple(q for q in sorted(masks) if q >> i & 1)
        groups.setdefault(lead, []).append(i)
    G = list(groups.values())
    rep = [0, 1] + [h[0] for h in G]
    return G, rep


def supports(n, key, prune=False, filter_w=False):
    """Return R,D,A,B,W,U...,H... and subsets that can tie at x>0."""
    e, p, L = key
    G, rep = grp(n, key)
    m = len(G)
    off = m + len(e)
    N = off + sum(a[0] for a in L)
    X = fmpz_mpoly_ctx.get(tuple("x" + str(i) for i in range(N)))
    g = X.gens()
    r = g[: m - 1] + (X.constant(1),)
    R = sum(r)
    I = rep[2:]
    wg = defaultdict(list)
    for i, M in enumerate(e):
        wg[M].append((g[m + i], (m + i - 1,), True))
    H = []
    d = off
    for Nl, l, u, f in L:
        t = g[d : d + Nl]
        d += Nl
        H.append(sum(prod(t[j] for j in k) for k in u))
        for k, M in f:
            wg[M].append((prod(t[j] for j in k), tuple(d - Nl + j - 1 for j in k), False))
    ineq = []
    support = []
    for M, Q in wg.items():
        for z, k, isext in Q:
            keep = [
                (1 << i) | (1 << j) for i, j in combinations(range(n), 2) if (M >> i) & (M >> j) & 1
            ]
            for i, Y in enumerate(e):
                if prune and M & Y == Y and not (M == Y and isext):
                    h = [0] * (len(g) - 1)
                    for j in k:
                        h[j] += 1
                    h[m + i - 1] -= 1
                    ineq.append(h)
                    keep = [q for q in keep if Y & q != q]
            if keep:
                support.append((z, keep))

    @lru_cache(None)
    def w(i, j):
        M = (1 << i) | (1 << j)
        return sum((v for v, a in support if M in a), X.constant(0)) if i != j else X.constant(0)

    a = [w(0, i) for i in I]
    b = [w(1, i) for i in I]
    P = [
        [
            (1 + sum(w(i, k) * v for k, v in zip(I, r)) if i == j else 0) - w(i, j) * t
            for j, t in zip(I, r)
        ]
        for i in I
    ]
    D = det(P)
    A = 1 + sum(q * j for q, j in zip(a, r))
    B = 1 + sum(q * j for q, j in zip(b, r))
    W = det([row + [q] for row, q in zip(P, a)] + [[-q * j for q, j in zip(b, r)] + [w(0, 1)]])
    H += [
        1 + sum(w(h[1] if i == h[0] else h[0], i) * rho for i, rho in zip(I, r))
        for h in G
        if len(h) > 1
    ]
    if A == 1:
        A = X.constant(1)
    if B == 1:
        B = X.constant(1)
    parts = [R, D, A, B, W if W else X.constant(1)] + H
    Y = [np.delete(y, m - 1, axis=1) for y in mat(parts)]
    if not filter_w:
        return Y, bool(W), G, ineq
    if W:
        TT = set(tuple(a) for a in np.delete(mat([D * A * B])[0], m - 1, axis=1))
        choose = [j for j, w in enumerate(Y[4]) if not all(tuple(w + r) in TT for r in Y[0])]
        kept = Y[4][choose]
    else:
        kept = []
    return Y, kept, G, ineq


def robustfan(P, kept, G, ineq, e, L, mode=13):
    Q = P.copy()
    Q[4] = kept
    base = Q[0].shape[1]
    sel = [i for i, x in enumerate(Q) if len(x) > 1]
    assert base + len(sel) <= 24, (base, len(sel))
    counts = len(sel)
    d = base + counts
    E = np.eye(d, dtype=np.int64)
    mats = [
        np.column_stack([Q[i], np.tile(E[base + j, base:], (len(Q[i]), 1))]) for j, i in enumerate(sel)
    ]

    # min Xi is linear for singletons; else -slack
    def h(i):
        if i in sel:
            return -E[base + sel.index(i)]
        return np.pad(Q[i][0], (0, counts))

    add = [h(1) + h(2) + h(3) - h(4) - h(0)]
    add.extend(np.pad(row, (0, counts)) for row in ineq)
    order = list(range(len(G) - 1))
    start = len(G) - 1
    for i, v in enumerate(e):
        add.append(-E[start + i] - h(0))
    start += len(e)
    for u, (a, l, H, F) in enumerate(L):
        for j in range(start, start + a):
            add.append(-E[j] - h(0) - h(5 + u))
        order += list(range(start, start + a))
        start += a
    order += list(range(len(G) - 1, len(G) - 1 + len(e)))
    order += list(range(base, d))
    A = np.vstack([np.array(add)] + mats)
    if mode > 9:
        if counts > 4:
            order = order[:3] + order[base:-4] + order[3:base] + order[-4:]
        Y = A[:, order]
        ix = np.lexsort(
            tuple(Y[:, i] for i in range(d)) + ((Y[:, 3:-4] != 0) @ 2 ** np.arange(max(d - 7, 0)),)
        )
        Y = Y[ix]
    else:
        order = list(range(d))
        Y = A
    stats = []
    assert Y.shape[0] <= 12288
    V = dd(Y, stats, mode)[:, np.argsort(order)]
    H = add[0]
    # the added restrictions can only create extra rays. Verify raw rank at every candidate
    v = V[V @ H > 0, :base]
    return np.array(sorted(set(map(tuple, v))), dtype=np.int64).reshape(-1, base), stats[0]


def fan3(key, k=4):
    e, p, L = key
    N = sum(x[0] for x in L)
    if not L:
        V = np.eye(2, dtype=np.int64)
        h = np.array([0, 0])
        P = [np.array([[0, 0]])]
    else:
        P = []
        off = 0
        for Ne, l, u, f in L:
            tag = lambda a, M: (
                tuple(int(j - off in a) for j in range(N)) + (int(M in (3, 5)), int(M == 3))
            )
            P.append(np.asarray([tag(a, 0) for a in u] + [tag(a, M) for a, M in f], dtype=np.int64))
            off += Ne
        V, _ = fan(P, (-1, -2))
        h = sum((V @ p0.T).min(axis=1) for p0 in P)
    T = V[:, -2]
    w = V[:, -1]
    S = w + 2 * T - h + sum(v * (T * (M in (3, 5)) + w * (M == 3)) for M, v in p)
    return V, w, S, P


def rawweights(n, key):
    return supports(n, key)[:3]


def axis_dimension(P):
    """Rank of differences in R,D,A,B,U,H (the W layer is inactive)."""
    rows = np.vstack([q[1:] - q[:1] for j, q in enumerate(P) if j != 4])
    return fmpz_mat(rows.tolist()).rank() if len(rows) else 0


def candidates(n, key):
    e, p, L = key
    P, kept, G, ineq = supports(n, key, True, True)
    dim = P[0].shape[1]
    if not len(kept):
        assert 3 not in e
        return np.zeros((0, dim), dtype=np.int64)
    try:
        rays, _ = robustfan(P, kept, G, ineq, e, L, 13)
    except (AssertionError, ArithmeticError, IndexError) as exc:
        # Empty-interior or oversized clipped cone. Revert to the complete base fan.
        full, subset, groups, _ = supports(n, key, False, True)
        assert groups == G
        if not len(subset):
            assert 3 not in e
            return np.zeros((0, dim), dtype=np.int64)
        full[4] = subset
        try:
            rays, _ = fan(full)
        except (AssertionError, ArithmeticError, IndexError):
            raise exc
    return rays


def effective_order(n, key):
    """Only the loops left after dropping s_all=1 enter the projective weight."""
    _, p, L = key
    return n - 2 + sum(ell for _, ell in p) + sum(t[1] for t in L)


def angular(n, key, k=4, stored=None, proposed=None):
    """Input coordinates omit x. Return the physical alpha coordinates as well."""
    e, p, L = key
    P, has_w, G = rawweights(n, key)
    dim = P[0].shape[1]
    m = len(G)
    if proposed is not None:
        assert stored is None
        cand = proposed
    elif stored is None:
        cand = candidates(n, key)
    else:
        cand = np.array([r["v"] for r in stored if not r["axis"]], dtype=np.int64).reshape(-1, dim)
    assert dim <= 20 and all(np.abs(q).max() < 10000 for q in P)
    assert not cand.size or np.abs(cand).max() <= 1000000
    axis = 3 not in e
    assert axis_dimension(P) == dim - int(not axis), (n, e)
    # check true ties by rank in the original fan
    B = np.stack([(cand @ p0.T).min(1) for p0 in P], axis=1)
    w = B[:, 1] + B[:, 2] + B[:, 3] - B[:, 4] - B[:, 0]
    valid = []
    for i, vec in enumerate(cand):
        if w[i] <= 0:
            continue
        Y = []
        for p0, h in zip(P, B[i]):
            y = p0[p0 @ vec == h]
            if len(y) > 1:
                Y.extend((y[1:] - y[0]).tolist())
        if len(Y) < dim - 1:
            continue
        if dim == 1 or fmpz_mat(Y).rank() == dim - 1:
            valid.append(i)
    R = cand[valid]
    w = w[valid]
    B = B[valid]
    hR, hD, hA, hB, hW = B.T[:5]
    hT = hD + hA + hB
    V = np.insert(R, m - 1, w, axis=1)
    visible = effective_order(n, key)
    assert visible <= k
    S = (
        w
        + sum(len(g) * V[:, j] for j, g in enumerate(G[:-1]))
        - visible * hR
        + hD
        - 2 * hT
        - sum((l + 1) * B[:, 5 + j] for j, (_, l, u, f) in enumerate(L))
        - sum(v * V[:, m + e.index(M)] for M, v in p)
    )
    S -= sum((len(h) - 1) * B[:, 5 + len(L) + a] for a, h in enumerate(h for h in G if len(h) > 1))
    for j, (N, l, u, f) in enumerate(L):
        off = m + len(e) + sum(z[0] for z in L[:j])
        V[:, off : off + N] += B[:, 5 + j, None]
    D = -V[:, m:] - hR[:, None]
    # Compare with the min(c_i)=0 chart on every single ray, including non-unit w.
    common = w + sum(len(g) * ((V[:, j] if j < m - 1 else 0) - hR) for j, g in enumerate(G))
    common += hD - 2 * hT
    common -= sum((l + 1) * B[:, 5 + j] + l * hR for j, (_, l, u, f) in enumerate(L))
    common -= sum(v * (V[:, m + e.index(M)] + hR) for M, v in p)
    common -= sum((len(h) - 1) * B[:, 5 + len(L) + a] for a, h in enumerate(h for h in G if len(h) > 1))
    assert np.array_equal(S, common)

    if axis:
        x = np.zeros(V.shape[1], dtype=np.int64)
        x[m - 1] = 1
        V = np.vstack((V, x))
        R = np.vstack((R, np.zeros(dim, dtype=np.int64)))
        S = np.append(S, 1)
        w = np.append(w, 1)
        D = np.vstack((D, np.zeros((1, D.shape[1]), dtype=np.int64)))

    assert len(w) > 0
    assert not len(valid) or has_w
    assert (V % w[:, None] == 0).all() and (S % w == 0).all() and (D % w[:, None] == 0).all()
    assert (D >= 0).all()
    full = []
    for i in range(len(w)):
        ax = bool(axis and i == len(w) - 1)
        full.append(
            dict(
                v=R[i].tolist(),
                w=int(w[i]),
                axis=ax,
                slope=int(S[i] // w[i]),
                physical=(V[i] // w[i]).tolist(),
                delta=(D[i] // w[i]).tolist(),
            )
        )
    assert len({tuple(r["physical"]) for r in full}) == len(full)
    if stored is not None:
        assert full == stored
    F = [R @ q.T for q in P]
    return full, [Y == Y.min(axis=1, keepdims=True) for Y in F]


def triples(key, k):
    e, p, L = key
    V, w, S, P = fan3(key, k)
    v0 = V[w == 0]
    s0 = S[w == 0]
    assert not np.any((v0[:, -2] > 0) & (s0 <= 0))
    assert not np.any((s0 == 0) & (v0.min(axis=1) < 0))
    mask = w > 0
    assert (w[mask] == 1).all() and not V[mask, -2].any()
    assert (V[mask, :-2] >= -1).all() and (V[mask, :-2] <= 0).all()
    full = []
    for v, s in zip(V[mask], S[mask]):
        delta = [int(M == 3) for M in e] + (-v[:-2]).tolist()
        full.append(dict(v=v.tolist(), w=1, axis=False, slope=int(s), physical=v.tolist(), delta=delta))
    F = [V[mask] @ q.T for q in P]
    return full, [Y == Y.min(axis=1, keepdims=True) for Y in F]


def faces(rays, F, n, dressed):
    """An entry is (i,j,indices on the minimal face,earlier witness)."""
    pairs = []
    for i, j in combinations(range(len(rays)), 2):
        a, b = rays[i], rays[j]
        diff = a["slope"] - b["slope"]
        if diff != 0 and not (
            dressed and any((t - u) * diff < 0 for t, u in zip(a["delta"], b["delta"]))
        ):
            continue
        meet = [Y[i] & Y[j] for Y in F]
        ok = [z.any() for z in meet]
        mask = np.ones(len(rays), dtype=bool)
        if n == 3:
            if not all(ok):
                continue
            active = list(range(len(F)))
        else:
            if not (ok[0] and ok[1] and all(ok[5:])):
                continue
            active = [0, 1] + list(range(5, len(F)))
            tieT = ok[2] and ok[3]
            tieW = ok[4] and not (a["axis"] or b["axis"])
            if not (tieT or tieW):
                continue
            if tieT:
                active.extend([2, 3])
            if tieW:
                active.append(4)
                mask &= np.array([not x["axis"] for x in rays], dtype=bool)
        for h in active:
            mask &= F[h][:, meet[h]].all(axis=1)
        ids = np.where(mask)[0].tolist()
        assert i in ids and j in ids
        m = min(ids, key=lambda z: (rays[z]["slope"], z))
        assert rays[m]["slope"] < min(a["slope"], b["slope"]), (n, i, j, ids, rays)
        pairs.append([i, j, ids, m])
    return pairs


def certify(key, n, k=4, dressed=False, stored=None):
    if n == 3:
        rays, F = triples(key, k)
    else:
        rays, F = angular(n, key, k, stored)
    bound = k if dressed or n == 3 else k + 1
    assert all(1 <= x["slope"] <= bound for x in rays)
    if dressed:
        assert all(all(t in (0, 1) for t in x["delta"]) for x in rays)
    return {"rays": rays, "conflicts": faces(rays, F, n, dressed)}
