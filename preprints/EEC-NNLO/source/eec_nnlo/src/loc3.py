"""Local contribution for CF^2 TF nf at mu=Q, open-angle convention.
Inputs are rational Laurent coefficients of GPLs with letters 0, +1, -1.
"""
from pathlib import Path
from mpmath import mp
from functools import lru_cache
from itertools import product
from math import factorial
import json,nlo
ROOT=Path(__file__).resolve().parents[1]
TABLE=json.loads((ROOT/'data/loc3_exact.json').read_text())
WORDS=[w for j in range(1,5) for w in product((-1,0,1),repeat=j)]
PURE=[w for w in WORDS if w[-1]]

def _series(x0,n,start,real=False):
    co={():[mp.one]+[mp.zero]*n}
    for w in PURE:
        if real and len(w)>3:continue
        tt=co[w[1:]]
        if x0==0 and w[0]==0:co[w]=[mp.zero]+[tt[j]/j for j in range(1,n+1)]
        else:
            h=1/(x0-w[0] if real else x0+mp.j*w[0])
            a=[start.get(w,mp.zero)]
            d=mp.zero
            for j in range(n):
                d=(tt[j]-d)*h
                a.append(d/(j+1))
            co[w]=a
    return co
def _eval(co,delta):
    return {w:mp.polyval(a[::-1],delta) for w,a in co.items()}

@lru_cache(maxsize=6)
def blocks(dps,j):
    n=int(3.4*dps+16)
    if j==0:return _series(mp.zero,n,{})
    x=mp.mpf('0.5')*mp.mpf('1.5')**(j-1)
    prev=blocks(dps,j-1)
    return _series(x,n,_eval(prev,x if j==1 else x/3))

def _direct(x):
    """G(w;i x), tangential direction +i, x>0. No numerical integration."""
    if not x>0:raise ValueError('x must be positive')
    j=0
    while x>mp.mpf('0.5')*mp.mpf('1.5')**j:j+=1
    if j==0 and x<mp.mpf('0.2'):
        n=int((mp.dps+4)/(-mp.log10(x)))+10
        a=_eval(_series(0,n,{}),x)
    else:
        center=mp.mpf('0.5')*mp.mpf('1.5')**(j-1) if j else 0
        a=_eval(blocks(mp.dps,j),x-center)
    return _trailing(a,x,4)

def _trailing(a,x,max_weight):
    a[(0,)]=mp.log(x)
    # shuffle off trailing 0's
    for k in range(2,max_weight+1):
        a[(0,)*k]=a[(0,)]**k/factorial(k)
        for r in range(1,k):
            for u in product((-1,0,1),repeat=k-r):
                if not u[-1]:continue
                w=u+(0,)*(r-1)
                a[w+(0,)]=(a[w]*a[(0,)]-sum(a[w[:i]+(0,)+w[i:]] for i in range(len(u))))/r
    return a


@lru_cache(maxsize=None)
def _pull(w):
    return [(v,(-1)**v.count(0)) for v in product(*[((0,a) if a else (0,)) for a in w])]

def _join(w,a,C):
    return mp.fsum(C[w[j:]]*mp.fsum(c*a[v].conjugate() for v,c in _pull(w[:j]))
                   for j in range(1,len(w)+1))

@lru_cache(maxsize=4)
def _conn(dps):
    base=_direct(mp.one)
    C={():mp.one}
    for w in WORDS:C[w]=base[w]-_join(w,base,C)
    return C

def gpls(x):
    """For large x, use inversion at x=1 with independently matched constants."""
    x=mp.mpf(x)
    if x<=1:return _direct(x)
    C=_conn(mp.dps)
    base=_direct(1/x)
    return {w:C[w]+_join(w,base,C) for w in [()]+WORDS}

def evaluate(z):
    z,extra=nlo._parse(z)
    with mp.extradps(extra):
        x=mp.sqrt(z/(1-z))
        q=mp.j*x
        a=gpls(x)
        out={}
        for k,d in TABLE.items():
            v=mp.fsum(a[tuple(w)]*mp.pi**(2*i)*mp.zeta(3)**j*mp.polyval(p[::-1],q)/
                    (q**r*(q-1)**s*(q+1)**t*l) for w,i,j,(r,s,t),l,p in d)
            if abs(v.imag)>mp.power(10,-mp.dps+extra-5)*max(1,abs(v.real)):
                raise ArithmeticError('Expected real answer')
            out[k]=v.real
        A=out['A']
        F=2*(nlo.components(z)[0]+2*nlo.identical(z)-out['H0']-3*A/2)
        C=out['E20']+out['E11']
        D=C+out['extra']
        out.update(F0=F,catani=C,D3=D,local_match=D-10*F/9)
        out['soft_mass_poly']=[out['logS2']-3*out['logS']+(5-mp.pi**2/3)*A+F,3*A-2*out['logS'],A]
    return out

@lru_cache(maxsize=1)
def _mom():
    return json.loads((ROOT/'results/loc3_mom.json').read_text())
def moment(name,k=0):
    """Exact SymPy integral with weight 6 z^(k+1)(1-z) for 0<=k<=8."""
    import sympy as s
    return s.sympify(_mom()[str(k)][name]['expr'])
def bernstein(name,k):
    """Exact SymPy integral with weight 6 z(1-z)*9*B_(8,k)(z)."""
    import sympy as s
    from math import comb
    if not 0<=k<=8:raise ValueError('expected 0<=k<=8')
    return s.expand(9*comb(8,k)*sum((-1)**j*comb(8-k,j)*moment(name,k+j) for j in range(9-k)))
def endpoint(name,side):
    """Dictionary from integer power of d to its polynomial in L=log(d)."""
    import sympy as s
    data=json.loads((ROOT/'results/loc3_end.json').read_text())[str(side)][name]
    assert all(int(k)%2==0 for k in data)
    return {int(k)//2:s.sympify(v) for k,v in data.items()}

def _real(y):
    """Real HPL at sqrt(z), positive tangential base."""
    n=int(3.4*mp.dps+16)
    x=mp.zero
    a={():mp.one}
    while x<y:
        z=min(y,(1+x)/2)
        a=_eval(_series(x,n,a,True),z-x)
        x=z
    return _trailing(a,y,3)

def combined(z):
    """Second evaluator from the compact GPL tables, including all NLO-dependent terms."""
    data=json.loads((ROOT/'data/loc3_combined.json').read_text())
    z,extra=nlo._parse(z)
    with mp.extradps(extra):
        x,y=mp.sqrt(z/(1-z)),mp.sqrt(z)
        vals={'q':(mp.j*x,gpls(x),mp.one),'y':(y,_real(y),1-z)}
        out={}
        for key,terms in data.items():
            def term(t,w,i,j,r,l,p):
                X,a,d=vals[t]
                return mp.pi**(2*i)*mp.zeta(3)**j*mp.polyval(p[::-1],X)*X**r*a[tuple(w)]/(l*d)
            u=mp.fsum(term(*row) for row in terms)
            if abs(u.imag)>mp.power(10,-mp.dps+extra-5)*max(mp.one,abs(u.real)):
                raise ArithmeticError('expected real answer')
            out[key]=u.real
        out['local_match']=out['D3']-10*out['F0']/9
    return out
