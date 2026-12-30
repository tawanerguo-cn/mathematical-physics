"""Exact FP reduction of even rational densities on the folded collision chart.

The upper tangent is 1-u^2. J(b,w)=FP int_0^1 G(w;u²) du/(u²-b).
The lower tangent is immaterial for these half-integral powers.
"""
from flint import fmpq as Q,fmpq_poly as P,fmpq_series as S,ctx
from collections import defaultdict
from functools import lru_cache
from math import comb
x=P([0,1])
def plus(dst,src,c=Q(1)):
    if c:
        for k,t in src.items():
            dst[k]=dst.get(k,Q(0))+t*c
            if not dst[k]:del dst[k]
    return dst
def scale(src,c):return plus({},src,c)
@lru_cache(None)
def moment(w,n,j=0):
    # [h^n log^j(h)]G(w;1-h)
    if j>len(w)or n<0:return {}
    if not n and not j:
        return {}if w and len(set(w))==1 and w[0]in (0,1)else {('C',w):Q(1)}
    if not w:return {}
    a,t=w[0],w[1:]
    if not n:return scale(moment(t,0,j-1),Q(1,j)) if a==1 else {}
    out={}
    if a==1:plus(out,moment(t,n,j))
    else:
        for k in range(1,n+1):plus(out,moment(t,n-k,j),-Q(1,1-a)**k)
    plus(out,moment(w,n,j+1),-j-1)
    return scale(out,Q(1,n))
@lru_cache(None)
def boundary(b,m,w):
    # [h^0] sqrt(1-h) (1-h-b)^m G_w(1-h), all explicit logarithms suppressed.
    if b!=1:return scale(moment(w,0),Q(1-b)**m)
    if m>0:return {}
    ans={};v=Q(1)
    for i in range(-m+1):
        plus(ans,moment(w,-m-i),v*((-1)**(-m)))
        v*=Q(2*i-1,2*i+2)
    return ans

@lru_cache(None)
def primitive(b,m,w):
    # FP int_0^1 (u²-b)^m G_w(u²) du
    if m==-1 and b:
        return {('J',b,w):Q(1)}
    if not b:
        k=Q(1,2*m+1);r=m
        C=scale(boundary(0,r,w),k)
    else:
        assert m<=-2
        r=m+1;k=Q(1,2*r*b)
        C=scale(boundary(b,r,w),k)
        plus(C,primitive(b,r,w),-k*(2*r+1))
    if w:
        a=w[0];t=w[1:]
        # u² (u²-b)^r / (u²-a) = (u²-b)^r + a*(u²-b)^r/(u²-a).
        plus(C,primitive(b,r,t),-2*k)
        if a:
            if a==b:plus(C,primitive(b,r-1,t),-2*k*a)
            elif r>=0:
                assert not b
                plus(C,primitive(a,-1,t),-2*k*a*Q(a)**r)
                for i in range(r):plus(C,primitive(0,i,t),-2*k*Q(a)**(r-i))
            else:
                d=Q(a-b)
                plus(C,primitive(a,-1,t),-2*k*a*d**r)
                for j in range(r,0):plus(C,primitive(b,j,t),2*k*a*d**(r-j-1))
    return C

@lru_cache(None)
def denominators(coeffs):
    d=P(list(coeffs))
    out=[]
    bits=d
    for b in (0,1,-1):
        h=0
        while bits and not bits%(x-b):
            h+=1;bits//=x-b
        if not h:continue
        inv=d//(x-b)**h
        old=ctx.cap
        try:
            ctx.cap=h
            q=P((S(inv(x+b).coeffs()).inv()).coeffs())
        finally:ctx.cap=old
        out.append((b,h,q))
    assert len(bits)==1,d
    return out
def partial(num,den):
    q,r=divmod(num,den)
    for i,c in enumerate(q.coeffs()):
        if c:yield 0,i,c
    if r:
        for b,h,q in denominators(tuple(den.coeffs())):
            for i,c in enumerate(r(x+b).mul_low(q,h).coeffs()):
                if c:yield b,i-h,c
def odd(num,den,w):
    """Return sparse {('C',w):q, ('J',±1,w):q}, q exact FLINT fmpq."""
    if not num:return {}
    w=tuple(w)
    assert all(a in (-1,0,1)for a in w)
    c=den.coeffs();a=num.coeffs()
    par=next(i%2 for i,t in enumerate(c)if t)
    if any(c[1-par::2]):
        num*=den(-x);den*=den(-x)
        c=den.coeffs();a=num.coeffs()
        par=0
    assert not any(a[1-par::2])
    m,n=P(a[par::2]),P(c[par::2])
    v={}
    for b,i,t in partial(m,n):
        plus(v,primitive(b,i,w),t)
    return v
