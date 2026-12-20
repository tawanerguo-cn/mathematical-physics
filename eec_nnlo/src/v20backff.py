"""Exact Fff at y=1-z. Rows give ascending powers of log(y), starting at y^-1.
The PP, PS, SS inputs and their rational multipliers are shared with v20ffcol.
"""
from v20rfseven_guard import install
if __name__ == '__main__':
    install(910)
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import product
from math import comb
import json
from flint import ctx, fmpq as Q
import sympy as s
import v20ffcol as small

OUT = small.OUTPUT.with_name('v20backff.json')
BASIS = small.BASIS
ONE = ((), 0, 0, 0)
ODD = ('G', 'V0', 'V1')


def _add(out, src, scale=1):
    for k, v in src.items():
        out[k] += scale*v


def _keep(out):
    return {k: v for k, v in out.items() if v}


def _sum(*items):
    out = defaultdict(Q)
    for scale, pieces in items:
        _add(out, pieces, scale)
    return _keep(out)


@lru_cache(None)
def _shuffle(u, v):
    if not u or not v:
        return {u+v: 1}
    ans = Counter()
    for a, w in ((u[:1], _shuffle(u[1:], v)), (v[:1], _shuffle(u, v[1:]))):
        for t, n in w.items():
            ans[a+t] += n
    return dict(ans)


@lru_cache(None)
def _endpoint(w):
    """Regularized H_w(1) in the positive HPL convention."""
    if not w:
        return Q(1)
    if w[0] == 1:
        sh = _shuffle((1,), w[1:])
        return -sum((_endpoint(t)*v for t, v in sh.items() if t != w), Q(0))/sh[w]
    return {(0, 1): Q(1), (0, 0, 1): Q(1), (0, 1, 1): Q(1),
            (0, 0, 0, 1): Q(2, 5), (0, 0, 1, 1): Q(1, 10),
            (0, 1, 0, 1): Q(3, 10), (0, 1, 1, 1): Q(2, 5)}[w]


@lru_cache(None)
def _split_log(w):
    """Shuffle every final 0 into an explicit factor of log(y)."""
    if not w or w[-1] != 0:
        return {(w, 0, 0, 0): Q(1)}
    sh = _shuffle((0,), w[:-1])
    ans = defaultdict(Q)
    for (v, j, k, l), c in _split_log(w[:-1]).items():
        ans[v, j+1, k, l] += c
    for t, n in sh.items():
        if t != w:
            _add(ans, _split_log(t), -n)
    return {key: v/sh[w] for key, v in ans.items() if v}


@lru_cache(None)
def _flip(w):
    """H_w(1-y) = sum_{w=uv} (-1)^|u| H_{1-u}(y) Reg H_v(1)."""
    ans = defaultdict(Q)
    for i in range(len(w)+1):
        r = (-1)**i*_endpoint(w[i:])
        if not r:
            continue
        K, J = {0:(0, 0), 2:(1, 0), 3:(0, 1), 4:(2, 0)}[len(w)-i]
        for (v, j, k, l), c in _split_log(tuple(1-a for a in w[:i])).items():
            ans[v, j, k+K, l+J] += r*c
    return _keep(ans)


def _log_z(row):
    ans = defaultdict(Q)
    for (w, j, k, l), c in row.items():
        for v, n in _shuffle((1,), w).items():
            ans[v, j, k, l] -= n*c
    return _keep(ans)


@lru_cache(None)
def _base(tag):
    if isinstance(tag, tuple):
        # A=dx/x and B=(omega_1+omega_-1)/2. No C survives.
        assert set(tag) <= {'A', 'B'}
        return _sum(*((Q(1, 2**len(tag)), _flip(v)) for v in
                      product(*[(0, 1) if a == 'A' else (1,) for a in tag])))
    if tag == '1':
        return {ONE: Q(1)}
    if tag in ('lt', 'lt**2', 'lt**3'):
        return {((), ('lt', 'lt**2', 'lt**3').index(tag)+1, 0, 0): Q(1)}
    if tag in ('L2z', 'L3z', 'S'):
        return _flip({'L2z': (0, 1), 'L3z': (0, 0, 1), 'S': (0, 1, 1)}[tag])
    if tag == 'L2z*lt':
        return {(v, j+1, k, l): value for (v, j, k, l), value in _base('L2z').items()}
    if tag == 'R':
        return {((0, 0, 1), 0, 0, 0): Q(1), ((), 0, 0, 1): Q(-1),
                ((), 1, 1, 0): Q(-1), ((1,), 2, 0, 0): Q(-1, 2)}
    raise KeyError(tag)


def _pack(poly, pole):
    # Multiply through by y*(1-y)^5. Return coefficients in ascending y.
    a = [Q(0)]*11
    for shift, c in poly:
        assert -5 <= shift <= 4
        for j in range(6+shift):
            a[j+1] += c*(-1)**j*comb(5+shift, j)
    for j in range(6):
        a[j] += pole*(-1)**j*comb(5, j)
    return tuple(a)


def _ps():
    """Independent signs at every letter. All odd-C words already vanish by
    parity. Here we also cancel every even positive number of C letters.
    """
    rows = defaultdict(lambda: [Q(0)]*11)
    for ch, w, j, k, l, p, r in small._terms():
        if ch != 'PS':
            continue
        for v in product(*[('A',) if not a else ('B', 'C') for a in w]):
            if v.count('C') % 2:
                continue
            sign = (-1)**sum(a == -1 and b == 'C' for a, b in zip(w, v))
            row = rows[v, j, k, l]
            for i, c in enumerate(_pack(p, r)):
                row[i] += sign*c
    good = {key: tuple(p) for key, p in rows.items() if any(p)}
    assert not any('C' in w for w, *_ in good)
    return good, len(rows), sum('C' in w for w, *_ in rows)


@lru_cache(None)
def columns():
    """Generating function for y*(1-y)^5*F keyed by (basis, M, Z, T) powers."""
    out = defaultdict(lambda: [Q(0)]*11)
    def put(tag, j, k, l, p):
        a = _base(tag)
        for _ in range(j):
            a = _log_z(a)
        for (v, m, z2, z3), c in a.items():
            key = v, m, k+z2, l+z3
            for i, x in enumerate(p):
                out[key][i] += c*x

    for (w, j, k, l), p in _ps()[0].items():
        put(w, j, k, l, p)
    odd = {}
    for ch, w, j, k, l, p, r in small._terms():
        if ch == 'PS':
            continue
        if ch == 'SS' and w in ('u', 'g', 'odd3', 'L2zu'):
            if not p and not r:
                continue
            assert (w, j, k, l) not in odd
            odd[w, j, k, l] = _pack(p, r)
            continue
        put(w, j, k, l, _pack(p, r))
    P, R = odd['g', 0, 0, 0], odd['u', 2, 0, 0]
    def times(x, v):
        return tuple(x*c for c in v)
    assert odd == {('g', 0, 0, 0): P, ('u', 1, 0, 0): times(-1, P),
                   ('u', 2, 0, 0): R, ('g', 1, 0, 0): times(-2, R),
                   ('odd3', 0, 0, 0): times(4, R), ('u', 0, 1, 0): times(-2, R),
                   ('L2zu', 0, 0, 0): times(2, R)}
    out['G', 0, 0, 0] = P
    out['V0', 0, 0, 0] = R
    out['V1', 1, 0, 0] = R
    ans = {key: tuple(p) for key, p in out.items() if any(p)}
    for (w, m, k, l), p in ans.items():
        assert m <= 3 and (k, l) in BASIS
        assert w in ODD or not w or w[-1] == 1
    return ans


def _basis(end):
    @lru_cache(None)
    def regular(w):
        if not w:
            return [Q(1)]+[Q(0)]*end
        u = regular(w[1:])
        if w[0] == 0:
            assert not u[0]
            return [Q(0)]+[u[n]/n for n in range(1, end+1)]
        a = [Q(0)]
        h = Q(0)
        for n in range(1, end+1):
            h += u[n-1]
            a.append(h/n)
        return a
    ans = {w: {(0, 0): regular(w)} for w, *_ in columns() if w not in ODD}
    # V1 = 2G - 3*zeta2/sqrt(z), with zero leading constant.
    h, v, u = [Q(1)], [Q(0)], [Q(0)]
    H = Q(0)
    for n in range(1, end+1):
        h.append(h[-1]*(2*n-1)/(2*n))
        v.append(((2*n-1)*v[-1]-Q(2, n))/(2*n))
        q = Q(1, n*n)-H/n
        u.append(((2*n-1)*u[-1]+2*q-2*(v[-1]-v[-2]))/(2*n))
        H += Q(1, n)
    ans['G'] = {(0, 0): [x/2 for x in v], (1, 0): [x*3/2 for x in h]}
    ans['V1'] = {(0, 0): v}
    ans['V0'] = {(0, 0): u, (0, 1): [x*7/2 for x in h]}
    return ans


def _raw(N):
    if not isinstance(N, int) or N < -1:
        raise ValueError(N)
    length = N+2
    basis = _basis(length-1)
    out = defaultdict(lambda: [Q(0)]*length)
    for (w, j, k, l), p in columns().items():
        for (a, b), values in basis[w].items():
            seq = out[j, k+a, l+b]
            for i, r in enumerate(p):
                if r:
                    for n in range(length-i):
                        seq[n+i] += r*values[n]
    for values in out.values():
        for _ in range(5):
            for n in range(1, length):
                values[n] += values[n-1]
    return out


def coefficients(N=320):
    """Exact [y^n log(y)^j], y=1-z. T[n] is ordered j=0,1,2,3."""
    raw = _raw(N)
    return {n: tuple(sum(small._sym(u[n+1])*BASIS[k, l] for (j, k, l), u in raw.items()
                         if j == power) for power in range(4)) for n in range(-1, N+1)}


def read(path=OUT):
    return small.read(path)



@lru_cache(None)
def majorant():
    """b[j,r] bounds |c[n,j]| by sum_r b[j,r] binomial(n+1+r,r).
    Separate each rational prefactor at the pole y=1 before taking moduli.
    """
    out = [[Q(0)]*6 for _ in range(4)]
    for (w, j, k, l), p in columns().items():
        C = 2**(k+l)*{'G': 4, 'V1': 2, 'V0': 13}.get(w, 1)
        for h in range(11):
            a = abs(sum(p[i]*comb(i, h) for i in range(h, 11)))
            if h >= 5:
                out[j][0] += C*a*2**(h-5)
            else:
                out[j][5-h-int(w == ())] += C*a
    return tuple(tuple(map(small._sym, b)) for b in out)


def tail_bound(y, N=320):
    """Bounds the four unweighted tails for |1-z|=y, as exact rationals."""
    t = small._radius(y)
    if not isinstance(N, int) or N < -1:
        raise ValueError(N)
    basis = [sum(comb(N+2+r, r-h)*t**h/(1-t)**(h+1)
                 for h in range(r+1)) for r in range(6)]
    return tuple(t**(N+1)*sum(b*x for b, x in zip(row, basis)) for row in majorant())


def sum_ball(y, N=320, digits=60, table=None, include_tail=True):
    """Arb ball around the finite sum, with the absolute tail by default."""
    from flint import arb
    if table is None:
        table = coefficients(N)
    t = small._radius(y)
    with ctx.workdps(digits):
        y0 = arb(small._q(t))
        M = y0.log()
        numbers = {s.S.One: arb(1), s.pi**2: arb.pi()**2, s.zeta(3): arb(3).zeta(),
                   s.pi**4: arb.pi()**4}
        def value(expr):
            return sum(arb(small._q(a))*numbers[w] for w, a in expr.as_coefficients_dict().items())
        columns0 = [arb(0) for _ in range(4)]
        for n in range(N, -2, -1):
            for j, e in enumerate(table[n]):
                columns0[j] = columns0[j]*y0+value(e)
        total = sum(x*M**j for j, x in enumerate(columns0))/y0
        if include_tail:
            bound = sum(arb(small._q(x))*abs(M)**j for j, x in enumerate(tail_bound(t, N)))
            total += arb(0, bound)
        return total



@lru_cache(maxsize=2)
def _archived(back):
    return read() if back else small.read()


def enclose(z, N=320, digits=100):
    """One ball for any open angle z, using the nearer of the two endpoints."""
    t = small._radius(z)
    back = t > s.Rational(1, 2)
    T = _archived(back) if N <= 320 else None
    if back:
        return sum_ball(1-t, N, digits, T)
    return small.enclose(t, N, digits, T)


def open_interval_bound(N=320):
    """Absolute truncation bounds on the two halves in increasing z order."""
    if not isinstance(N, int) or N < 6:
        raise ValueError('N must be at least six')
    return tuple(sum(v*s.Rational(7, 10)**j for j, v in enumerate(bound('0.5', N)))
                 for bound in (small.tail_bound, tail_bound))

def run(N=320):
    ctx.threads = 1
    data = coefficients(N)
    ps, before, count = _ps()
    records = [
        dict(basis=list(w) if isinstance(w, tuple) else w,
             log_y=m, zeta2=k, zeta3=l, polynomial_ascending_y=list(map(str, p)))
        for (w, m, k, l), p in columns().items()]
    info = dict(scope='a^3 C_F (T_F n_f)^2, Born dz, mu=Q, open angle',
                variable='y=1-z', ordering=[f'log^{j}(y)' for j in range(4)],
                min_n=-1, max_n=N, radii=[1]*4, half_integers=False,
                coefficient_bound='|c[n,j]| <= sum_r b[j,r]*binomial(n+1+r,r)',
                b=[[str(x) for x in row] for row in majorant()],
                coefficients={str(n): list(map(str, row)) for n, row in data.items()})
    path = OUT if N == 320 else OUT.with_name(f'v20backff_n{N}.json')
    path.write_text(json.dumps(info, indent=1)+'\n', encoding='utf-8')
    if N == 320:
        form = dict(formula='y*(1-y)^5 Fff = sum P(y)*basis(y)*log(y)^m*zeta(2)^k*zeta(3)^l',
                    convention='List bases are HPLs in y with H_1(y)=-log(1-y). G, V0, V1 see derivations/v20backff.md.',
                    ps_before=before, ps_even_C_groups_cancelled=count,
                    ps_remaining=len(ps), terms=len(records), rows=records)
        OUT.with_name('v20backff_basis.json').write_text(
            json.dumps(form, indent=1)+'\n', encoding='utf-8')
    print('Fff', len(data), 'LP', data[-1], 'NLP', data.get(0))
    print('PS', before, '->', len(ps), 'even-C cancellations', count)
    return data


if __name__ == '__main__':
    import sys
    run(*map(int, sys.argv[1:]))
