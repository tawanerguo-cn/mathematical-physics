"""Matched Fff open-angle decomposition at a^3 in Born dz normalization.

The four-body expression integrates the renormalized vacuum polarization
with u=s34 and the collinear counterterm restricted to u<x(1-x).
"""
from functools import lru_cache
import json
from math import ceil
from pathlib import Path
import mpmath as mp
from flint import ctx,arb,arb_poly,acb
from v20vv import _gpl

ROOT = Path(__file__).resolve().parents[1]

def read(stem):
    return json.loads((ROOT/'results'/(stem+'.json')).read_text(encoding='utf-8'))

PS = read('ps_hpl')
SS = json.loads((ROOT/'data'/'nlo_ss_coeffs.json').read_text(encoding='utf-8'))
WORDS = {tuple(w) for row in PS for w,*_ in row}
assert all(not w or w[-1]!=0 for w in WORDS)

@lru_cache(None)
def _pp_table():
    import sympy as sp
    z = sp.Symbol('z')
    pp = read('ibp_pp')
    def row(n):
        record = []
        for word,coeff in pp['Q'+str(n)].items():
            num,den = sp.fraction(sp.cancel(sp.sympify(coeff)))
            # Keep integer polynomials in z to avoid machine constants.
            def poly(f):
                return tuple(map(int,reversed(sp.Poly(f,z,domain=sp.ZZ).all_coeffs())))
            record.append((word,poly(num),poly(den)))
        return record
    return [row(n) for n in range(3)]

def _pp(z,L,M,Z,T):
    li = z.polylog(2)
    basis = {'1':arb(1),'lt':M,'lt**2':M**2,'lt**3':M**3,'lt**2*lz':M**2*L,
             'lt*zeta2':M*Z,'zeta2':Z,'zeta3':T,'L2z':li,'L2z*lt':li*M,
             'L3z':z.polylog(3),'L3t':(1-z).polylog(3)}
    return [sum(arb_poly(list(a))(z)/arb_poly(list(b))(z)*basis[w] for w,a,b in row)
            for row in _pp_table()]

def _S(x,T):
    if x<0:
        return _S(-x/(1-x),T)+(1-x).log()**3/6
    l = (1-x).log()
    return T+l*l*x.log()/2+l*(1-x).polylog(2)-(1-x).polylog(3)

def _ss(z,L,M,Z,T):
    s = z.sqrt()
    d = z.polylog(2)
    g = s.polylog(2)-(-s).polylog(2)
    u,v = s.atanh(),-M/2
    a = [arb(1),M/2-L,L**2-L*M-2*Z]
    b = [u,g-L*u,L**2*u-2*L*g+4*(s.polylog(3)-(-s).polylog(3)-_S(s,T)+_S(-s,T))-2*(Z-d)*u]
    h = [v,d-L*v,L**2*v-2*L*d+4*z.polylog(3)+(Z-d)*M-2*_S(z,T)]
    def value(label):
        total = arb(0)
        for j,row in enumerate(SS[label]):
            f,k,t = [arb_poly(p[::-1])(z)/(n*z**m) for p,n,m in row[:3]]
            total += f*a[j]+k*b[j]/s+t*h[j]/z
        return total
    return value('B'),value('C')

def _ps(z,L,Z,T,gp):
    p2 = 1-1/z
    p = [p2**k for k in range(10)]
    def poly(coeff):
        return sum(p[i//2]*n/d for i,n,d in coeff)
    vals = []
    for row in PS:
        x = sum(poly(a)/poly(b)*L**j*Z**k*T**l*gp[tuple(w)] for w,j,k,l,(a,b) in row)
        if not x.imag.contains(0):
            raise ArithmeticError('non-real mixed channel')
        vals.append(x.real)
    return vals

def _assemble(z,gp):
    Z,T = arb(2).zeta(),arb(3).zeta()
    L,M = z.log(),(1-z).log()
    d,c = arb(2)/3,arb(5)/3
    # Normalized average of 1/2 log^2 X - c log X, P(x)=1-2X.
    cut = arb(145)/18-Z
    coeff3 = 2*d*d*(c*c/2-Z+cut)
    # R,L1,L2 describe int du u^(v-1) D as R/v + L1 + v L2.
    # PP table stores R, -L1, L2. PS stores R, L1-cR, L2-cL1+c^2 R/2.
    a,q1,q2 = _pp(z,L,M,Z,T)
    r,y1,y2 = _ps(z,L,Z,T,gp)
    bss,css = _ss(z,L,M,Z,T)
    A = (a,r,arb(0))
    B = (-d*(q1+c*a),d*y1,bss)
    H4 = (2*d*d*(q2+c*q1-cut*a),2*d*d*(y2-(cut+c*c/2)*r),css)
    H3 = tuple(coeff3*x for x in A)
    return dict(A=A,B=B,H3=H3,H4=H4,H5=(arb(0),)*3,
                total=tuple(x+y for x,y in zip(H3,H4)))

POLES = [acb(0),acb(0,1),acb(0,-1)]

def enclose(z,digits=18,details=False):
    if not isinstance(digits,int) or digits<1:
        raise ValueError('digits must be positive')
    s = str(z)
    with ctx.workdps(max(len(s)+10,32)):
        v = arb(s)
        if not 0<v<1:
            raise ValueError('open angle required')
        guard = ceil(float(-min(v,1-v).log()/arb(10).log()))
    for e in (0,24,64):
        dps = digits+18+10*guard+e
        with ctx.workdps(dps):
            v = arb(s)
            # x=-i sqrt(z/(1-z)); rotate the letters instead of the path.
            gp = _gpl(WORDS,POLES,(v/(1-v)).sqrt(),ceil(3.322*dps),True)
            rows = _assemble(v,gp)
            result = {k:sum(t) for k,t in rows.items()}
            if all(x.is_finite() and x.rad()<arb(10)**(-digits)
                   for x in [*result.values(),*[q for row in rows.values() for q in row]]):
                return dict(**result,channels=rows,workdigits=dps) if details else result['total']
    raise ArithmeticError('requested precision not reached')

def evaluate(z,digits=18,details=False):
    """Total by default. details=True returns A, B, H3, H4, H5, total."""
    r = enclose(z,digits,True)
    with mp.workdps(r.pop('workdigits')):
        r.pop('channels')
        ans = {k:mp.mpf(x.mid()) for k,x in r.items()}
    return ans if details else ans['total']

def distribution():
    """Symbolic plus and contact coefficients. Read endpoint matching at mu=Q.

    Small/back arrays multiply plus prescriptions on 0..1, log powers
    ascending. The regular function is evaluate(z) minus the corresponding
    ordinary singular functions. H3,H4,H5 share this plus convention and
    the physical contact terms are supplied only for their sum.
    """
    import sympy as sp
    v = read('v20end')['Fff']
    k = sp.Rational(680,81)-8*sp.pi**2/27
    result = {q:sp.sympify(v[q]) for q in ('v0','v1','total')}
    for label,tree in [('small',[sp.Rational(3,4)]),('back',[-sp.Rational(3,2),-1])]:
        coeff = list(map(sp.sympify,v[label]))
        three = [k*t for t in tree]+[sp.S.Zero]*(len(coeff)-len(tree))
        result[label] = dict(H3=three,H4=[sp.expand(x-y) for x,y in zip(coeff,three)],
                             H5=[sp.S.Zero]*len(coeff),total=coeff)
    return result

if __name__=='__main__':
    import sys
    for z in sys.argv[1:] or ['0.5']:
        r = enclose(z,18,True)
        print(z,*(k+'='+r[k].str(22) for k in ('H3','H4','H5','total')))
