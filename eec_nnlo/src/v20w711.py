"""The parallel independent (7,11) period modulo ordinary MZVs.
Projective partial fractions and tangent Euler integrations reduce any allowed
GG numerator to 81 log forms, plus PG/GP forms. All operations are exact.
"""
from v20rfseven_guard import install
if __name__ == '__main__':
    install(870)
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations
from pathlib import Path
import json
from flint import ctx, fmpq as Q
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'results' / 'v20w711_forms.json'
MASK = (1, 2, 4, 7, 6, 8, 11, 10, 15)
NAMES = ('x', 'y', 'r', 'a', 'p', 's', 'd', 'q', 'T')
L = sp.Matrix([[int(bool(k & (1 << j))) for j in range(4)] for k in MASK])
PROTECTED = (4, 7)
exact = lambda v: Q(str(v))


def _keep(D):
    return {k: x for k, x in D.items() if x}


def _shift(e, *indices):
    out = list(e)
    for i, n in indices:
        out[i] += n
    return tuple(out)


@lru_cache(None)
def _basis(ids):
    return L[list(ids), :]


@lru_cache(None)
def _choice(ids):
    """Either a minimal dependent circuit or an independent completion."""
    if _basis(ids).rank() < len(ids):
        for n in range(2, 6):
            for C in combinations(ids, n):
                relation = _basis(C).T.nullspace()
                if not relation:
                    continue
                w, = relation
                assert all(w)
                pivot = next(i for i in C if i not in PROTECTED)
                p = w[C.index(pivot)]
                return pivot, tuple((i, exact(-v/p)) for i, v in zip(C, w) if i != pivot)
        raise ArithmeticError(ids)
    z = list(ids)
    for i in range(9):
        if len(z) < 4 and i not in z and _basis(tuple(z+[i])).rank() > len(z):
            z.append(i)
    return None, tuple(z)


@lru_cache(None)
def _coordinates(B):
    M = _basis(B).inv()
    return (tuple(tuple(exact(q) for q in row) for row in M.tolist()),
            tuple(tuple(exact(q) for q in row) for row in (L*M).tolist()))


def independent(e):
    """Yield c,B,v for each Laurent monomial c*prod L[i]^v[i] in a basis B."""
    if len(e) != 9 or sum(e) != -4 or min(e[i] for i in PROTECTED) < -1:
        raise ValueError(e)
    pending = {e: Q(1)}
    while pending:
        v, c = pending.popitem()
        if not c:
            continue
        pivot, B = _choice(tuple(i for i, n in enumerate(v) if n < 0))
        if pivot is not None:
            for i, a in B:
                u = _shift(v, (pivot, -1), (i, 1))
                pending[u] = pending.get(u, Q(0))+a*c
            continue
        coord = _coordinates(B)[1]
        poly = {tuple(min(0, n) for n in v): c}
        for i, n in enumerate(v):
            for _ in range(n):
                tmp = defaultdict(Q)
                for k, w in poly.items():
                    for j, a in zip(B, coord[i]):
                        if a:
                            tmp[_shift(k, (j, 1))] += w*a
                poly = _keep(tmp)
        for u, w in poly.items():
            yield w, B, u


def euler_step(e):
    """Return log coefficients, and one-b-higher GG, PG and GP remainder rows.
    The integers 3,1,2 denote GG, PG, GP in the original tensor ordering.
    """
    logs, rest = defaultdict(Q), defaultdict(Q)
    for c, B, v in independent(e):
        assert sum(v) == -4
        if all(v[i] == -1 for i in B):
            logs[v] += c
            continue
        j = next(i for i in B if v[i] != -1)
        # V = L[j] partial_{L[j]} in B coordinates. V(L[i]) = u[i]*L[j].
        u = tuple(z[B.index(j)] for z in _coordinates(B)[1])
        f = -c/(v[j]+1)
        K = _shift(v, (j, 1))
        for i, a in ((0, 2), (1, 2), (4, 2), (7, 2), (8, -8)):
            if u[i]:
                rest[3, _shift(K, (i, -1))] += a*u[i]*f
        for h, r, a, p in ((1, 2, 3, 4), (2, 5, 6, 7)):
            if v[p] < 0:
                assert v[p] == -1 and not u[p]
                # On p=0 the cross ratio is constant. Its derivative carries p.
                m = _shift(K, (p, 1))
                rest[h, _shift(m, (0, -1), (a, -1))] += u[0]*f
                rest[h, _shift(m, (1, -1), (r, -1))] -= u[1]*f
            else:
                for i, sign in ((0, 1), (r, 1), (1, -1), (a, -1)):
                    if u[i]:
                        rest[h, _shift(K, (i, -1))] += sign*u[i]*f
    rest = _keep(rest)
    for h, u in rest:
        assert sum(u) == -4 and min(u[i] for i in PROTECTED) >= -1
        assert h == 3 or u[4 if h == 1 else 7] >= 0
    return _keep(logs), rest


def descend(e, depth=5):
    """Expansion through b^depth in normalized periods. Every non-log step
    has an explicit b. After depth=5 this suffices for the bare finite part.
    """
    work = {tuple(e): Q(1)}
    out = defaultdict(Q)
    for j in range(depth+1):
        next_step = defaultdict(Q)
        for u, c in work.items():
            logs, tail = euler_step(u)
            for v, x in logs.items():
                out[j, 3, v] += c*x
            if j == depth:
                continue
            for (h, v), x in tail.items():
                if h == 3:
                    next_step[v] += c*x
                else:
                    out[j+1, h, v] += c*x
        work = _keep(next_step)
    return _keep(out)


def log_forms():
    return [tuple(-int(i in ids) for i in range(9)) for ids in combinations(range(9), 4)
            if _basis(ids).det()]


def evaluate(forms, cut=5):
    """forms is a list of dicts (b power, tensor code, exponents) -> coefficient.
    Values include b^3 from the energy integrals, with angular gamma factors
    omitted. They belong to the exact alternating-Euler-sum presentation.
    """
    import v20jetind_exact as E
    from v20jetind_reduce import reduce_all, Rat
    if not 0 <= cut <= 5:
        raise ValueError(cut)
    previous = E.N
    try:
        E.N = cut
        expressions = defaultdict(lambda: Rat([], prec=7))
        for i, terms in enumerate(forms):
            for (n, h, powers), v in terms.items():
                if n > cut:
                    continue
                # PG: reflect x,y. GP: the second component is P and the sign
                # convention in the unused G leg can be chosen opposite.
                if h == 1:
                    assert powers[4] >= 0
                    # Positive p factors cannot be assigned to the unused pole.
                    exps = _expand_absent(powers, 4, 2)
                elif h == 2:
                    assert powers[7] >= 0
                    exps = _expand_absent(powers, 7, 5)
                else:
                    assert h == 3
                    exps = {powers: Q(1)}
                for q, x in exps.items():
                    if h == 1:
                        q = (q[1], q[0])+q[2:]
                    expressions[h != 3, ((i,), 0), h, q] += Rat([0]*n+[v*x], prec=7)
        data = reduce_all(_keep_series(expressions))
        raw = [(o, J, c, k, list(map(str, x.coeffs()))) for (o, J, c, k), x in data.items()]
        G = E.periods(cut)
        total = [[E.O]*(cut+1) for _ in forms]
        for side in sorted(set(t[0] for t in raw)):
            R = E.transport(side, G, raw)
            d = len(R[0][0])
            for o, (i,), _, idx, poly in raw:
                if o != side:
                    continue
                p, v = divmod(idx, d)
                for j, z in enumerate(poly):
                    for k in range(cut+1-j):
                        total[i][j+k] += R[p][k][v]*Q(z)
        return total
    finally:
        E.N = previous


def _keep_series(data):
    return {k: v for k, v in data.items() if v.coeffs()}


def _expand_absent(q, p, r):
    from math import comb
    return {_shift(q, (p, -q[p]), (1, i), (r, q[p]-i)): Q(comb(q[p], i))
            for i in range(q[p]+1)}


def verify_mzv(row):
    for j, poly in enumerate(row):
        for m, c in poly.terms():
            assert not any(m[3:]) and m[0] % 2 == 0
            assert m[0]+3*m[1]+5*m[2] <= j, (j, m, c)


def run():
    from v20jetind_exact import decode
    ctx.threads = 1
    basis = log_forms()
    assert len(basis) == 81
    results = evaluate([{(0, 3, e): Q(1)} for e in basis])
    rows = []
    for e, series in zip(basis, results):
        verify_mzv(series)
        rows.append(dict(den=[NAMES[i] for i, n in enumerate(e) if n],
                         normalized=list(map(lambda u: str(decode(u)), series))))
    result = dict(normalization='b^3 times energy integral, GG orientation, angular gamma factors removed',
                  forms=len(basis), weights=list(range(6)), letters_after_sum=['pi^2','zeta(3)','zeta(5)'],
                  variables=NAMES, masks=MASK, rows=rows)
    OUT.write_text(json.dumps(result, indent=1)+'\n', encoding='utf-8')
    print('81/81 ordinary MZV through weight five', flush=True)


if __name__ == '__main__':
    run()

