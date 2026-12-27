"""Smaller exact lifting for cuts with both measured legs at a common vertex on each side."""

from fan import supports, dd
from functools import reduce
from math import gcd
import numpy as np


def cone(P, kept, G, ineq, e, L, fixA=None, fixR=None):
    assert np.array_equal(P[2], P[3]) and e[0] == 3
    n = P[0].shape[1]
    j = len(G) - 1
    assert all(not Q[:, j].any() for i, Q in enumerate(P) if i != 4)
    assert set(map(tuple, kept[kept[:, j] == 1] - np.eye(n, dtype=np.int64)[j])) == set(
        map(tuple, P[1])
    )
    assert not (kept[:, j] > 1).any()
    sel = [
        i
        for i, Q in enumerate(P)
        if i not in (3, 4) and len(Q) > 1 and (i != 2 or fixA is None) and (i != 0 or fixR is None)
    ]
    d = n + len(sel)
    E = np.eye(d, dtype=np.int64)

    def pad(x):
        return np.pad(x, [(0, 0)] * (x.ndim - 1) + [(0, d - n)])

    def h(i):
        if i in sel:
            return -E[n + sel.index(i)]
        return pad(P[i][(fixA if i == 2 else fixR if i == 0 else 0) or 0])

    w = 2 * h(2) - h(0) - E[j]
    add = [w]
    add.extend(pad(np.asarray(a)) for a in ineq)
    for i, t in enumerate(e):
        add.append(-E[j + i] - h(0))
    off = j + len(e)
    for k, (a, l, H, F) in enumerate(L):
        for i in range(off, off + a):
            add.append(-E[i] - h(0) - h(5 + k))
        off += a
    blocks = [np.asarray(add)]
    for i, S in enumerate(P):
        if i == 3:
            continue
        if i == 4:
            S = kept[kept[:, j] == 0]
            if len(S):
                blocks.append(pad(S) - h(1) - E[j])
        elif len(S) > 1:
            blocks.append(pad(S) - h(i))
    A = np.vstack(blocks)
    A = np.unique(A[A.any(1)], axis=0)
    return A, w, n, sel


def runcone(A, w, n, sel, order=None, mode=13):
    d = A.shape[1]
    if order is None:
        order = list(range(d))
    Y = A[:, order]
    if mode >= 10:
        ix = np.lexsort(
            tuple(Y[:, i] for i in range(d)) + ((Y[:, 3:-4] != 0) @ 2 ** np.arange(max(d - 7, 0)),)
        )
        Y = Y[ix]
    stats = []
    V = dd(Y, stats, mode)[:, np.argsort(order)]
    cand = V[V @ w > 0, :n]
    S = set()
    for v in cand:
        z = reduce(gcd, v)
        if not z:
            continue  # A loose auxiliary minimum can project to the origin.
        S.add(tuple(v // z))
    return S, stats[0]


def reduced(n, key, mode=13):
    e, p, L = key
    P, kept, G, ineq = supports(n, key, True, True)
    A, w, base, sel = cone(P, kept, G, ineq, e, L)
    start = len(G) - 1
    order = [
        *range(start),
        *range(start + len(e), base),
        *range(start, start + len(e)),
        *range(base, A.shape[1]),
    ]
    if n == 7:
        # Place the independent measured-pair length last among physical columns.
        ids = sorted(range(start, base), key=lambda j: (e[j - start].bit_count(), e[j - start]))
        assert not L and ids[0] == start
        order = [*range(start), *ids[1:], ids[0], *range(base, A.shape[1])]
    v, st = runcone(A, w, base, sel, order, mode)
    return np.asarray(sorted(v), dtype=np.int64).reshape(-1, base), st
