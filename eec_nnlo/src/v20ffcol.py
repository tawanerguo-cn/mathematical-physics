"""Exact Fff columns in the open-angle Born dz convention, mu=Q.

coefficients(N)[n] and read()[n] contain the three powers of log(z) in
ascending order. tail_bound(z,N) bounds the three *unweighted* remainders.
Only coefficients of C_F (T_F n_f)^2 are included.
"""
from v20rfseven_guard import install
if __name__ == '__main__':
    install(850)
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from math import comb
from pathlib import Path
import json

from flint import fmpq as Q, ctx, arb
import sympy as s

ROOT = Path(__file__).resolve().parents[1]
OUTPUT = ROOT / 'results' / 'v20ffcol.json'
Z, T = s.zeta(2), s.zeta(3)
BASIS = {(0, 0): s.S.One, (1, 0): Z, (0, 1): T, (2, 0): Z**2}
D = Q(8, 9)


def _input(name):
    return json.loads((ROOT / name).read_text(encoding='utf-8'))


def _sym(a):
    return s.Rational(int(a.p), int(a.q))


def _q(a):
    return Q(int(a.p), int(a.q))


def _split(poly, pole):
    """Laurent polynomial P and flag e encode P(z)/(1-z)^e.
    Return a finite Laurent polynomial and a scalar multiple of 1/(1-z).
    """
    assert pole in (0, 1)
    a = defaultdict(Q)
    c = Q(0)
    for i, v in poly.items():
        if not pole:
            a[i] += v
        else:
            c += v
            for j in range(min(i, 0), max(i, 0)):
                a[j] += v if i < 0 else -v
    return tuple(sorted((i, v) for i, v in a.items() if v)), c


def _pp_pref(r):
    z = s.Symbol('z')
    a, b = (s.Poly(p, z, domain=s.QQ) for p in s.fraction(s.cancel(s.sympify(r))))
    m = min(i for (i,) in b.as_dict())
    q = b.degree() - m
    assert q in (0, 1) and b.as_expr() == s.expand(b.nth(m)*z**m*(1-z)**q)
    return _split({i-m: _q(v / b.nth(m)) for (i,), v in a.as_dict().items()}, q)


def _ps_pref(nd):
    """In y=x^(-2)=1-1/z all denominators are y^q (y-1)^d."""
    a, b = nd
    assert all(i >= 0 and i % 2 == 0 for row in nd for i, _, _ in row)
    q = min(i//2 for i, _, _ in b)
    d = max(i//2 for i, _, _ in b) - q
    assert {i//2: Q(n, m) for i, n, m in b} == {
        q+j: (-1)**(d-j)*comb(d, j) for j in range(d+1)}
    p = defaultdict(Q)
    for i, n, m in a:
        h = i//2
        for j in range(h+1):
            p[q+d-h+j] += Q(n, m)*(-1)**(q+d+h+j)*comb(h, j)
    return _split(p, q)


def _ss_pref(nd, shift):
    p, m, h = nd
    return _split({i-h-shift: Q(v, m) for i, v in enumerate(reversed(p))}, 0)


# The SS basis uses odd functions divided by sqrt(z), and the last rational
# multiplier in each row includes 1/z. Entries are (j, zeta2-power, basis, factor).
SS = (
    (((0, 0, '1', 1),), ((0, 0, 'u', 1),), ((0, 0, 'lt', Q(-1, 2)),)),
    (((0, 0, 'lt', Q(1, 2)), (1, 0, '1', -1)),
     ((0, 0, 'g', 1), (1, 0, 'u', -1)),
     ((0, 0, 'L2z', 1), (1, 0, 'lt', Q(1, 2)))),
    (((2, 0, '1', 1), (1, 0, 'lt', -1), (0, 1, '1', -2)),
     ((2, 0, 'u', 1), (1, 0, 'g', -2), (0, 0, 'odd3', 4),
      (0, 1, 'u', -2), (0, 0, 'L2zu', 2)),
     ((2, 0, 'lt', Q(-1, 2)), (1, 0, 'L2z', -2), (0, 0, 'L3z', 4),
      (0, 1, 'lt', 1), (0, 0, 'L2z*lt', -1), (0, 0, 'S', -2)))
)


@lru_cache(None)
def _terms():
    """Return (channel, analytic basis, log power, zeta powers, P, residue)."""
    terms = []
    def add(channel, basis, j, k, l, pref, factor=1):
        poly, pole = pref
        assert (k, l) in BASIS and 0 <= j <= 2
        terms.append((channel, basis, j, k, l,
                      tuple((i, v*factor) for i, v in poly), pole*factor))

    pp = _input('results/ibp_pp.json')['C_pp']
    for w, r in pp.items():
        h = _pp_pref(r)
        if w == 'L3t':
            # Li3(1-z) = zeta3 + zeta2*lt + R(z) - log(z)*lt^2/2.
            add('PP', '1', 0, 0, 1, h)
            add('PP', 'lt', 0, 1, 0, h)
            add('PP', 'R', 0, 0, 0, h)
            add('PP', 'lt**2', 1, 0, 0, h, Q(-1, 2))
        else:
            a = w.split('*') if '**' not in w else [w]
            if w == 'lt**2*lz':
                a = ['lt**2', 'lz']
            f = '*'.join(v for v in a if v not in ('zeta2', 'zeta3', 'lz')) or '1'
            add('PP', f, int('lz' in a), int('zeta2' in a), int('zeta3' in a), h)
    assert not s.cancel(s.sympify(pp['lt**2*lz']) - s.sympify(pp['L3t'])/2)

    ps = _input('results/ps_hpl.json')
    for index, factor in ((0, -D), (2, D)):
        go = Counter((tuple(w), j, k, l, _ps_pref(nd)) for w, j, k, l, nd in ps[index])
        for (w, j, k, l, h), count in go.items():
            assert not w or (w[-1] and set(w) <= {-1, 0, 1})
            assert go[tuple(-i for i in w), j, k, l, h] == count
            if w and next(i for i in w if i) < 0:
                continue
            add('PS', w, j, k+int(index == 0), l, h, factor*count*(2 if w else 1))

    data = _input('data/nlo_ss_coeffs.json')['C']
    for row, records in zip(SS, data, strict=True):
        for i, (group, record) in enumerate(zip(row, records[:3], strict=True)):
            h = _ss_pref(record, int(i == 2))
            for j, k, f, v in group:
                add('SS', f, j, k, 0, h, v)
    return tuple(terms)


def _bases(N):
    """Taylor coefficients through N. All arithmetic is rational."""
    @lru_cache(None)
    def parity(w):
        if not w:
            return [Q(1)]+[Q(0)]*N, [Q(0)]*(N+1)
        a = w[0]
        e, o = parity(w[1:])
        E = [Q(0)]
        O = [-a*e[0] if a else o[0]]
        assert a or not e[0]
        for n in range(1, N+1):
            if a:
                f, g = e[n-1]+a*o[n-1], o[n-1]+a*(e[n-1]-e[n])
            else:
                f, g = e[n], o[n]
            E.append((2*(n-1)*E[-1]+f)/(2*n))
            O.append((2*(n-1)*O[-1]+g)/(2*n+1))
        return E, O

    basis = {w: parity(w)[0] for _, w, *_ in _terms() if isinstance(w, tuple)}
    parity.cache_clear()
    basis['1'] = basis[()]
    def put(label, f):
        basis[label] = [f(i) for i in range(N+1)]
    H, H2, Ho = [Q(0)], [Q(0)], [Q(1)]
    for i in range(1, 2*N+2):
        H.append(H[-1]+Q(1, i))
        H2.append(H2[-1]+Q(1, i*i))
        Ho.append(Ho[-1]+Q(1, 2*i+1))
    def positive(label, f):
        put(label, lambda n: f(n) if n else Q(0))
    positive('lt', lambda n: Q(-1, n))
    positive('lt**2', lambda n: 2*H[n-1]/n)
    positive('lt**3', lambda n: -3*(H[n-1]**2-H2[n-1])/n)
    positive('L2z', lambda n: Q(1, n*n))
    positive('L3z', lambda n: Q(1, n**3))
    positive('L2z*lt', lambda n: -H2[n-1]/n-2*H[n-1]/(n*n))
    positive('R', lambda n: H2[n-1]/n+H[n-1]/(n*n))
    positive('S', lambda n: H[n-1]/(n*n))
    put('u', lambda n: Q(1, 2*n+1))
    put('g', lambda n: Q(2, (2*n+1)**2))
    put('odd3', lambda n: Q(2, (2*n+1)**3)-2*H[2*n]/(2*n+1)**2)
    positive('L2zu', lambda n: H2[n]/(2*n+1)+2*(H[n]+2*Ho[n-1])/(2*n+1)**2)
    return basis


def _raw(N, split=False):
    if not isinstance(N, int) or N < -1:
        raise ValueError(N)
    terms = _terms()
    m = -min(i for *_, poly, _ in terms for i, _ in poly)
    basis = _bases(N+m)
    assert m == 5
    out = defaultdict(lambda: [Q(0)]*(N+m+1))
    for ch, w, j, k, l, poly, pole in terms:
        dest = out[ch if split else 'sum', j, k, l]
        seq = basis[w]
        if pole:
            h = Q(0)
            for n in range(N+1):
                h += seq[n]
                dest[n+m] += pole*h
        for shift, a in poly:
            for i in range(N-shift+1):
                dest[i+shift+m] += a*seq[i]
    for v in out.values():
        assert not any(v[:m-1])
    return {key: v[m-1:] for key, v in out.items()}


def coefficients(N=320):
    """Exact [z^n log(z)^j] table as a dict keyed by n=-1,...,N."""
    raw = _raw(N)
    return {n: tuple(sum(_sym(u[n+1])*BASIS[k, l]
                         for (_, j, k, l), u in raw.items() if j == power)
                     for power in range(3)) for n in range(-1, N+1)}


def read(path=OUTPUT):
    data = json.loads(Path(path).read_text(encoding='utf-8'))
    return {int(n): tuple(map(s.sympify, v)) for n, v in data['coefficients'].items()}


# Absolute uniform coefficient bounds for the analytic, zeta-free functions.
MAXIMA = {'1': 1, 'lt': 1, 'lt**2': 2, 'lt**3': 6, 'L2z': 1,
          'L3z': 1, 'L2z*lt': 2, 'R': 3, 'S': 1, 'u': 1, 'g': 2,
          'odd3': 4, 'L2zu': 2}


@lru_cache(None)
def majorant():
    """Pairs A_j,B_j with |c[n,j]| <= A_j+B_j*(n+1) for all n>=0."""
    A, B = [Q(0)]*3, [Q(0)]*3
    for _, w, j, k, l, poly, pole in _terms():
        bound = (1 if isinstance(w, tuple) else MAXIMA[w])*2**(k+l)
        A[j] += bound*sum(abs(a) for _, a in poly)
        B[j] += bound*abs(pole)
    return tuple((_sym(a), _sym(b)) for a, b in zip(A, B))



def _equations():
    """Triangular equations (lambda D + gamma - delta*z)b = sum (a+b*z)u.
    D=z(1-z)*d/dz.  The last entry in each row is the coefficient at n=0.
    """
    eq = {
        '1': (1, 0, 0, (), 1),
        'lt': (1, 0, 0, (('1', 0, -1),), 0),
        'lt**2': (1, 0, 0, (('lt', 0, -2),), 0),
        'lt**3': (1, 0, 0, (('lt**2', 0, -3),), 0),
        'L2z': (1, 0, 0, (('lt', -1, 1),), 0),
        'L3z': (1, 0, 0, (('L2z', 1, -1),), 0),
        'L2z*lt': (1, 0, 0, (('lt**2', -1, 1), ('L2z', 0, -1)), 0),
        'S': (1, 0, 0, (('lt**2', Q(1, 2), Q(-1, 2)),), 0),
        'R': (1, 0, 0, (('lt**2', Q(1, 2), Q(-1, 2)), ('L2z', 0, 1)), 0),
        'u': (2, 1, 1, (('1', 1, 0),), 1),
        'g': (2, 1, 1, (('u', 2, -2),), 2),
        'lt*u': (2, 1, 1, (('lt', 1, 0), ('u', 0, -2)), 0),
        'odd3': (2, 1, 1, (('g', 1, -1), ('lt*u', 1, -1)), 2),
        'L2zu': (2, 1, 1, (('L2z', 1, 0), ('lt*u', -2, 2)), 0),
        (): (2, 0, 0, (), 1),
        ('o',): (2, 1, 0, (), 0),
    }
    def visit(w):
        if w in eq:
            return
        a, u = w[0], w[1:]
        visit(u)
        v = ('o',)+u
        rhs = ((u, 0, 1), (v, 0, a)) if a else ((u, 1, 0),)
        eq[w] = (2, 0, 0, rhs, 0)
        rhs = ((v, 0, 1), (u, -a, a)) if a else ((v, 1, 0),)
        eq[('o',)+w] = (2, 1, 0, rhs, sum(b*eq[t][-1] for t, b, _ in rhs))
    for _, w, *_ in _terms():
        if isinstance(w, tuple):
            visit(w)
    return eq


def _transport(eq, end):
    state = {w: Q(initial) for w, (*_, initial) in eq.items()}
    yield state
    for n in range(1, end+1):
        new = {}
        for w, (lam, g, d, rhs, _) in eq.items():
            new[w] = ((lam*(n-1)+d)*state[w] +
                      sum(a*new[u]+b*state[u] for u, a, b in rhs))/(lam*n+g)
        state = new
        yield state


def _dyadic_ceiling(x, bits=40):
    y = x*(1 << bits)
    return s.Rational(-(-int(y.p)//int(y.q)), 1 << bits)


@lru_cache(maxsize=16)
def difference_majorant(N, order=2):
    """Three rows [|c_N|, |Delta c_N|, ..., sup_{n>N}|Delta^order c_n|].
    Entries are dyadic upper bounds. The differences point backwards.
    """
    if not isinstance(order, int) or order < 1 or N < 4+order:
        raise ValueError('need a positive order and N >= 4+order')
    eq = _equations()
    # Every polynomial in the unfactored form has shifts -5..4.
    m = N+1-4-order
    partial, recent = defaultdict(Q), {}
    for n, b in enumerate(_transport(eq, N+5)):
        if n <= N:
            for w, v in b.items():
                partial[w] += v
        if n >= m:
            recent[n] = b
    V = [{}]
    for w, (lam, g, d, rhs, _) in eq.items():
        forcing = sum((abs(a)+abs(b))*V[0][u] for u, a, b in rhs)
        V[0][w] = max(abs(recent[m][w]), Q(forcing)/(lam+g-d))
    for h in range(1, 10+order):
        prev = V[-1]
        V.append({w: ((lam*h+g-d)*prev[w] +
                      sum((abs(a)+abs(b))*prev[u] for u, a, b in rhs))/(lam*(m+h)+g)
                  for w, (lam, g, d, rhs, _) in eq.items()})
    # Accumulate the exact anchor values before bounding the zetas. For all
    # future n, center the polynomial (1-z)^order z^5 times the prefactor at z=1.
    values, poly = defaultdict(Q), defaultdict(Q)
    for _, w, j, k, l, p, pole in _terms():
        for h in range(order):
            v = sum((-1)**i * comb(h, i)*sum(a*recent[N-i-shift][w] for shift, a in p)
                    for i in range(h+1))
            if pole:
                u = partial[w] if h == 0 else sum(
                    (-1)**i * comb(h-1, i)*recent[N-i][w] for i in range(h))
                v += pole*u
            values[j, h, k, l] += v
        for shift, a in p:
            assert -5 <= shift <= 4
            for i in range(6+shift):
                poly[w, j, k, l, order+i] += (-1)**i*comb(5+shift, i)*a
        for i in range(6):
            poly[w, j, k, l, order-1+i] += (-1)**i*comb(5, i)*pole
    bounds = [[Q(0)]*(order+1) for _ in range(3)]
    for (j, h, k, l), v in values.items():
        bounds[j][h] += abs(v)*2**(k+l)
    for (w, j, k, l, h), v in poly.items():
        bounds[j][order] += abs(v)*2**(k+l)*V[h][w]
    return tuple(tuple(map(_dyadic_ceiling, row)) for row in bounds)

def _radius(z):
    if isinstance(z, float):
        z = Fraction.from_float(z)
    if not isinstance(z, (Fraction, str, int, s.Rational, Q)):
        raise TypeError('use a decimal string or an exact rational radius')
    t = s.Rational(str(z))
    if not 0 < t < 1:
        raise ValueError('expected a positive radius below one')
    return t


def tail_bound(z, N=320):
    """Exact rational bounds for the three unweighted remainders, |z|=z."""
    t = _radius(z)
    if not isinstance(N, int) or N < -1:
        raise ValueError(N)
    bounds = [A+B*(N+2+t/(1-t)) for A, B in majorant()]
    if N >= 6:
        for j, row in enumerate(difference_majorant(N)):
            bounds[j] = min(bounds[j], sum(b/(1-t)**h for h, b in enumerate(row)))
    return tuple(t**(N+1)/(1-t)*x for x in bounds)


def cauchy_bound(r):
    """Bounds for each column after removing its z^-1 term, on |z|=r."""
    t = _radius(r)
    return tuple(A/(1-t)+B/(1-t)**2 for A, B in majorant())


def enclose(z, N=320, digits=50, table=None):
    """Arb enclosure of the physical sum including the proven truncation error."""
    t = _radius(z)
    if table is None:
        table = coefficients(N)
    with ctx.workdps(digits):
        y = arb(_q(t))
        L, pi, z3 = y.log(), arb.pi(), arb(3).zeta()
        def value(expr):
            return sum(arb(_q(a))*pi**i*z3**j for (i, j), a in
                       s.Poly(expr, s.pi, s.zeta(3), domain=s.QQ).as_dict().items())
        cols = [arb(0) for _ in range(3)]
        for n in range(N, -2, -1):
            for j, u in enumerate(table[n]):
                cols[j] = cols[j]*y+value(u)
        return sum((x/y+arb(0, arb(_q(b))))*L**j
                   for j, (x, b) in enumerate(zip(cols, tail_bound(t, N))))


def run(N=320):
    ctx.threads = 1
    coeff = coefficients(N)
    data = dict(scope='Born, mu=Q, a^3 C_F (T_F n_f)^2, open dz',
                ordering=['log^0(z)', 'log^1(z)', 'log^2(z)'],
                min_n=-1, max_n=N, radii=[1, 1, 1],
                bound='abs(c[n,j]) <= A[j] + B[j]*(n+1) for n>=0',
                majorant_AB=[[str(a), str(b)] for a, b in majorant()],
                coefficients={str(n): list(map(str, values)) for n, values in coeff.items()})
    if N >= 6:
        data['difference_order'] = 2
        data['difference_bounds'] = [[str(x) for x in row] for row in difference_majorant(N)]
        data['difference_convention'] = 'absolute bounds on c[N], c[N]-c[N-1], sup_{n>N} |c[n]-2*c[n-1]+c[n-2]|'
    filename = OUTPUT if N == 320 else OUTPUT.with_name(f'v20ffcol_n{N}.json')
    filename.write_text(json.dumps(data, indent=1)+'\n', encoding='utf-8')
    print('Fff', len(coeff), 'rows, leading', coeff[-1], 'constant', coeff.get(0))
    print('A,B', majorant())
    return coeff


if __name__ == '__main__':
    import sys
    run(*map(int, sys.argv[1:]))
