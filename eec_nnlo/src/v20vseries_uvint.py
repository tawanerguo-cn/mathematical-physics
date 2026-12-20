"""Integrate the UV coefficient on both half-k paths by rational primitives and GPL endpoint values."""
from functools import lru_cache
from collections import defaultdict
from fractions import Fraction as F
from math import factorial
from flint import fmpq as Q, fmpq_poly as P,fmpq_series as S,ctx
import v20vseries_uvsource as src
from v20vseries_half import plus,mul,shuffle,scale
x=src.X
ONE={():1}
Z2={(0,1):-1};Z3={(0,0,1):-1}
Z22=mul(Z2,Z2)
ZETA=(ONE,Z2,Z3,Z22)

@lru_cache(None)
def limit(w,e,n,j=0):
    """Coefficient h^n log(h)^j of G_w(e+(1-2e)h)."""
    if not w:return ONE if not n and not j else {}
    if j>len(w):return {}
    if not n and not j:return {w:1}if e else {}
    p=w[0]if not e else 1-w[0]
    t=w[1:]
    if not n:return scale(limit(t,e,0,j-1),F(1,j))if not p else {}
    if not p:z=limit(t,e,n,j).copy()
    else:
        z={}
        for r in range(1,n+1):plus(z,limit(t,e,n-r,j),F(-1,p**r))
    if j<len(w):plus(z,limit(w,e,n,j+1),-j-1)
    return scale(z,F(1,n))

@lru_cache(None)
def mon(w,a,n):
    """FP integral of (s-a)^n G_w(s), 0..1. Nonnegative n used with a=0."""
    if n==-1:return {(a,)+w:1}
    r=n+1
    v={}
    for side in (0,1):
        if side==a and r<0:
            plus(v,limit(w,side,-r),(-1 if side==0 else (-1)**(-r)))
        else:plus(v,limit(w,side,0),(2*side-1)*F(side-a)**r)
    if w:
        b,t=w[0],w[1:]
        if r>0:
            assert not a
            if not b:plus(v,mon(t,0,r-1),-1)
            else:
                for j in range(r):plus(v,mon(t,0,j),-b**(r-1-j))
                plus(v,mon(t,b,-1),-b**r)
        elif a==b:plus(v,mon(t,a,r-1),-1)
        else:
            d=F(b-a)
            plus(v,mon(t,b,-1),-d**r)
            for j in range(1,-r+1):plus(v,mon(t,a,-j),d**(r+j-1))
    return scale(v,F(1,r))

@lru_cache(None)
def blocks(h,l):
    d=(x*(x-2))**h*(x-1)**l
    inv={}
    for a,m in enumerate((h,l,h)):
        if m:
            p=d//(x-a)**m
            with ctx.workprec(ctx.prec):
                old=ctx.cap
                try:
                    ctx.cap=m
                    q=(S(p(x+a).coeffs())).inv()
                    inv[a,m]=P(q.coeffs())
                finally:ctx.cap=old
    return d,inv
def pf(v,h,l):
    d,inv=blocks(h,l)
    q,r=divmod(v,d)
    for i,c in enumerate(q.coeffs()):
        if c:yield 0,i,c
    for (a,m),p in inv.items():
        u=p.mul_low(r(x+a),m)
        for j,c in enumerate(u.coeffs()):
            if c:yield a,j-m,c
def projected(p,w,j,r,side):
    # Input denominator [k(1-k)]^(r+7) (1-2k)^(r+1), k=s/2 or 1-s/2.
    h,l=7+r,1+r
    d=(src.L*src.D**r).gcd(p)
    for f in (x,x-1,2*x-1):
        while d and not d%f:
            if f==x-1:break
            if f==x and not d%(x-1):
                p//=x*(1-x);d//=x*(1-x);h-=1
            elif f==2*x-1:
                p//=(1-2*x);d//=(1-2*x);l-=1
            else:break
    t=p(1-x/2 if side else x/2)*Q(2)**(2*h-1)*(-1)**(h+l+side*l)
    f=list(pf(t,h,l))
    word=tuple((0,2,1)[i] for i in w)
    v={}
    for k in range(len(word)+1):
        if k and word[-k]:break
        g=word[:len(word)-k];u={}
        for a,n,c in f:plus(u,mon(g,a,n),F(int(c.p),int(c.q)))
        if k:u=mul(u,{(2,)*k:1})
        plus(v,mul(u,ZETA[j]))
    return v

def integrate(nmax,verbose=False):
    from time import perf_counter
    st=perf_counter()
    out=defaultdict(dict)
    for side in range(2):
        v=src.output(nmax,side)
        assert not any(v[:4])
        if verbose:print('source',side,round(perf_counter()-st,2),flush=True)
        for r,a in enumerate(v):
            for (c,q,k,w,j),p in a.items():
                plus(out[c,q,k,r-5],projected(p,w,j,r,side))
        if verbose:print('integrated',side,round(perf_counter()-st,2),flush=True)
    phase=(ONE,{():-3},plus({():7},Z2,-2),plus(plus({():-15},Z2,6),Z3,F(8,3)))
    sig=defaultdict(dict)
    for (c,q,k,n),a in out.items():
        for l in range(4-q):plus(sig[c,q+l-2,k,n],mul(a,phase[l]))
    return {k:t for k,t in sig.items()if t}
