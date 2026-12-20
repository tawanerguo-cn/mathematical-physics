"""Exact double-primary detector subchannel for the leading nf power.
Run: python src/ibp_pp.py --derive    (regenerate analytic coefficients).
     python src/ibp_pp.py             (evaluate the saved formula).
Conventions and proof: derivations/ibp_pp.md. No external utilities needed.
"""
from __future__ import annotations
import argparse
import functools
import json
from pathlib import Path
import mpmath as mp

OUT = Path(__file__).resolve().parents[1] / 'results'
NAMES = "z lz lt zeta2 zeta3 L2z L3z L3t"
KEYS = ['Q0', 'Q1', 'Q2', 'B_pp', 'C_pp']


def derive():
    """Rational decomposition followed by analytic integrations of the DE solution."""
    import sympy as sp
    z, lz, lt, z2, z3, L2, L3, R3 = sp.symbols(NAMES)
    s, w, k = sp.symbols('s w k')
    t = 1-z
    negops = [
        z/t,
        z/t**2,
        z*(1+z)/t**3,
        z*(1+4*z+z**2)/t**4,
    ]
    def polylog(j, flip):
        if j<=0:
            x=-z/t if flip else z
            if not flip:
                return negops[-j]
            return [x/(1-x), x/(1-x)**2, x*(1+x)/(1-x)**3,
                    x*(1+4*x+x**2)/(1-x)**4][-j]
        return [None,lt,-L2-lt**2/2,z3+z2*lt-lz*lt**2/2+lt**3/6-L3-R3][j] if flip else [None,-lt,L2,L3][j]

    @functools.lru_cache(None)
    def monomial(p, degree, flip):
        # p>=0 means s^p. p=-1 means 1/s.
        if p==-1:
            assert flip and degree in (1,2)
            return [None,z2,2*z3][degree]
        if not flip:
            return sp.factorial(degree)/sp.Integer(p+1)**(degree+1)
        return sum((-1)**j*sp.binomial(p,j)*monomial(j,degree,False) for j in range(p+1))

    @functools.lru_cache(None)
    def log_moment(n, degree, flip=False):
        # (1-zs)^(-n) with log^degree(1/s), or log^degree(1/(1-s)) if flip.
        b = sp.Poly(sp.rf(k,n-1)/sp.factorial(n-1),k)
        x = -z/t if flip else z
        val = sum(c*polylog(degree+1-j,flip) for ((j,),c) in b.terms())
        return sp.factorial(degree)*val / x / (t**n if flip else 1)

    def dilog_moment(n):
        if n==1:
            h = L3+lz*lt**2/2+lt*(z2-L2-lz*lt)+z3-R3
            return (-z2*lt-h)/z
        return z2*(t**(1-n)-1)/((n-1)*z) - sum(log_moment(j,1,True) for j in range(1,n))/(n-1)

    def integrate(term,degree=0,flip=False,dilog=False):
        # First remove poles at s=0; expand exactly in w=1-zs.
        zero = sp.cancel((s*term)).subs(s,0)
        val = 0
        if zero!=0:
            val += zero*(z3 if dilog else monomial(-1,degree,flip))
            term=sp.cancel(term-zero/s)
        converted=sp.cancel(term.subs(s,(1-w)/z))
        # sympy may leave w in a factored denominator. Remove it before collecting.
        numerator,denominator=sp.fraction(converted)
        dpoly=sp.Poly(denominator,w)
        assert len(dpoly.terms())==1
        [(d,dcoeff)] = dpoly.terms()
        for (p,),coeff in sp.Poly(numerator,w).terms():
            n=d[0]-p
            coeff=sp.factor(coeff/dcoeff)
            if n>0:
                val+=coeff*(dilog_moment(n) if dilog else log_moment(n,degree,flip))
            else:
                assert not dilog
                val+=coeff*sum((-z)**j*sp.binomial(-n,j)*monomial(j,degree,flip) for j in range(1-n))
        return val

    H2=s**3*(1-s)/(1-z*s)**4
    H3=H2*(1-s)
    DH3=4*(1-s)**3*s**3/(1-z*s)**5
    J4=(1-s)**3/(s*(1-z*s)**4)
    P1=s+s**2/2+s**3/3
    P2=s+s**2/4+s**3/9
    j0=integrate(J4,1,True)-integrate(J4*P1)
    j1=(integrate(J4,2,True)-integrate(J4*P1,1,True)
        +integrate(J4,dilog=True)-integrate(J4*P2))
    dh=[integrate(DH3,i,True)/sp.factorial(i) for i in range(3)]
    pieces=[]
    for i in range(3):
        pieces.append(t*integrate(H2,i,True)/sp.factorial(i) + z/t*(
            (1+t)*integrate(H3,i,True)/sp.factorial(i)
            -z*sum(dh[i-j]/sp.Integer(3)**(1+j) for j in range(i+1)) )
            + z**2/t*[0,j0,j1][i])
    def reduce(expr):
        num, den = sp.fraction(sp.together(expr))

        dic={str(sp.prod(x**n for x,n in zip([lz,lt,z2,z3,L2,L3,R3],idx))):
             str(sp.factor(sp.cancel(poly/den))) for idx,poly in sp.Poly(num,lz,lt,z2,z3,L2,L3,R3,domain="EX").terms()}
        return dic
    # Gamma(4)*Gamma(1-v)/Gamma(4-v).
    q0=pieces[0]
    q1=pieces[1]+sp.Rational(11,6)*pieces[0]
    q2=pieces[2]+sp.Rational(11,6)*pieces[1]+sp.Rational(85,36)*pieces[0]
    b=-sp.Rational(2,3)*(q1+sp.Rational(5,3)*q0)
    c=sp.Rational(4,9)*((sp.Rational(25,9)-2*z2)*q0+sp.Rational(10,3)*q1+2*q2)
    data={k:reduce(val) for k,val in zip(KEYS,(q0,q1,q2,b,c))}
    (OUT/'ibp_pp.json').write_text(json.dumps(data,indent=2)+'\n')
    return data


@functools.lru_cache(1)
def _load():
    import sympy as sp
    data=json.loads((OUT/'ibp_pp.json').read_text())
    args=sp.symbols(NAMES)
    return sp.lambdify(args,[sum(sp.sympify(k)*sp.sympify(c) for k,c in data[key].items()) for key in KEYS],modules='mpmath')


def coefficients(z):
    """Coefficients (Q0,Q1,Q2,B_pp,C_pp) for stripped PP contribution."""
    with mp.extradps(len(z)+12 if isinstance(z,str) else 0):
        z=mp.mpf(z)
        if not 0<z<1:
            raise ValueError('0 < z < 1 required')
        with mp.extradps(20+int(-6*mp.log10(z) - 2*mp.log10(1-z))):
            vals = _load()(z,mp.log(z),mp.log1p(-z),mp.zeta(2),mp.zeta(3),mp.polylog(2,z),mp.polylog(3,z),mp.polylog(3,1-z))
    return tuple(+v for v in vals)


def pp(z):
    q0,_,_,b,c=coefficients(z)
    return q0,b,c

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--derive',action='store_true')
    args=parser.parse_args()
    if args.derive:
        derive()
    mp.mp.dps=45
    for z in ('0.01','0.05','0.1','0.25','0.5','0.75','0.9','0.95','0.99'):
        print(z,*[mp.nstr(x,25) for x in pp(z)])
