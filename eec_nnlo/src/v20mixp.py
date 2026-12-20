"""Exact integration of the detector energy split for arbitrary rational RR kernels.

For f(t)=P(t)/Q(t), integrate t^(u nu) ((1-t)/(1+a t))^(v nu) f(t),
0<t<1. The Li_k evaluator handles v=0. The second evaluator covers both
nonzero exponents by adaptive geometric panels with a rigorous Arb enclosure.
"""
from flint import fmpq as F,fmpq_poly as P,arb,arb_series as Series,ctx
from itertools import combinations,permutations
from functools import lru_cache
from math import comb
from pathlib import Path
from collections import defaultdict,Counter
import json,time
ROOT=Path(__file__).resolve().parents[1]
X=P([0,1]);I=P([1])
EDGES=list(combinations(range(5),2))
def mpair(z):
    if isinstance(z,(tuple,list)):return tuple(map(F,z))
    return F(z),F(0)
def norm(x):return x[0]**2+x[1]**2
def wedge(p,q):
    def mul(x,y):return x[0]*y[0]-x[1]*y[1],x[0]*y[1]+x[1]*y[0]
    u=mul(p[0],q[1]);v=mul(q[0],p[1])
    return norm((u[0]-v[0],u[1]-v[1]))
def chart(z,rest,detectors=(0,1)):
    """Use the two tagged directions as axes. rest are three exact spinor pairs."""
    z=F(z)
    spin=[tuple(mpair(x)for x in p)for p in rest]
    assert len(spin)==3 and 0<z<1
    U=sum(norm(p[0])for p in spin)
    V=sum(norm(p[1])for p in spin)
    low=sum(wedge(p,q)for p,q in combinations(spin,2))/(U*V)
    assert low<z
    a=(z-low)/(1-z)
    H=z*(1+a)
    b=I+a*X
    i,j=detectors
    labels=[m for m in range(5)if m not in detectors]
    s={(1<<i)+(1<<j):a*a*X*(I-X)}

    pref=F(1)
    for m,p in zip(labels,spin):
        u,v=norm(p[0])/U,norm(p[1])/V
        assert u*v>0
        s[(1<<i)+(1<<m)]=a*v*(I-X)
        s[(1<<j)+(1<<m)]=a*u*X*b
        pref*=u*v
    for (m,p),(n,q) in combinations(zip(labels,spin),2):
        s[(1<<m)+(1<<n)]=wedge(p,q)*b/(U*V)
    for mask in range(32):
        if mask.bit_count()>=3:s[mask]=sum((s[e]for e in s if e.bit_count()==2 and mask&e==e),P())
    assert s[31]==b*H
    for m,p in s.items():
        assert p
        if p.degree()==2:assert p[1]**2>=4*p[0]*p[2]
        if all(m>>q&1 for q in detectors):assert p[2]<=0
    S=[s[(1<<j)+(1<<k)] for j,k in EDGES]
    # R is homogeneous of degree -2 in the masses. Multiplying the two
    # measured energies squared replaces b^2 by a^4 t^2 (1-t)^2.
    return dict(z=z,a=a,H=H,b=b,s=s,S=S,
                factor=a**5*pref*X**2*(I-X)**2/(2*z**2*(1-z)*H**3))
def compact(raw):
    """Collect D=4 raw trace rows without doing any division."""
    bags=defaultdict(Counter)
    for col,E,ex,c in raw:
        if c:
            assert sum(ex)==len(E)-2
            bags[col,tuple(sorted(E))][ex]+=c
    return {k:{e:q for e,q in m.items()if q} for k,m in bags.items()if any(m.values())}

def gluons():
    # The three independent packed antennae provide an economical alternative
    # to summing ghost diagrams. Also include photon=2, gluon pair {3,4}.
    from pure5_archive import kernels
    K=kernels()[0]
    for j,pg in enumerate(permutations((2,3,4))):
        legs=(0,1,*pg)
        def mask(m):return sum(1<<legs[int(i)-1]for i in m)
        for channel,(norm0,rows) in enumerate(K):
            if channel==2 and j:continue
            tab=[{'FAA':F(1,96)},
                 {'FAA':F(-1,96),'FFA':F(1,48)},
                 {'FAA':F(2,96),'FFA':F(-3,48),'FFF':F(1,24),'FFA_inv':F(-1,16)}][channel]
            if channel==1 and pg[-1]==2:tab['FFA_inv']=F(1,16)
            for den,num in rows:
                D=tuple(mask(m)for m,k in den for _ in range(k))
                for c,t in num:
                    w=[0]*32
                    for m,k in t:w[mask(m)]+=k
                    for col,co in tab.items():
                        yield col,D,tuple(w),co*int(c)/norm0
def grouped(src):
    if src=='RRg':return compact(gluons())
    from v4moments import rrblocks
    def raw():
        for col,c,E,p in rrblocks(src):
            if c[0]:
                for ex,k in p.terms():
                    v=[0]*32
                    for (i,j),h in zip(EDGES,ex):v[(1<<i)+(1<<j)]=int(h)
                    yield col,E,tuple(v),c[0]*k
    return compact(raw())

def reduced(tab,ch):
    """Exact univariate rational combination before energy integration."""
    masses=ch['s']
    @lru_cache(None)
    def poly(ex):
        out=I
        for m,k in enumerate(ex):
            if k:out=out*masses[m]**k
        return out
    den=Counter()
    for _,E in tab:den|=Counter(E)
    common=P([1])
    for k,p in den.items():common*=masses[k]**p
    result=defaultdict(P)
    for (c,E),m in tab.items():
        num=sum((v*poly(ex)for ex,v in m.items()),P())
        d=Counter(E);res=I
        for k,p in den.items():
            if p>d[k]:res=res*masses[k]**(p-d[k])
        result[c]+=num*res
    out={}
    common*=ch['b']
    for c,v in result.items():
        f=v*ch['factor']
        g=f.gcd(common)
        a,b=f//g,common//g
        if b[0]==0 or b(1)==0:raise ArithmeticError('a detector endpoint remains singular')
        out[c]=(a/b[0],b/b[0])
    return out
def evaluate_raw(tab,ch,t):
    """Same scalar blocks evaluated one by one, before cancellation."""
    W=ch['s'];d={k:v(t)for k,v in W.items()}
    acc=defaultdict(F)
    @lru_cache(None)
    def numerator(ex):
        r=F(1)
        for m,k in enumerate(ex):
            if k:r*=d[m]**k
        return r
    for (c,E),m in tab.items():
        num=sum(q*numerator(ex)for ex,q in m.items())
        for j in E:num/=d[j]
        acc[c]+=num
    return {k:q*ch['factor'](t)/ch['b'](t)for k,q in acc.items()}
def subst(p,x):
    v=arb(0)
    for c in p.coeffs()[::-1]:v=v*x+arb(c)
    return v

def taylor(p,r,j):
    return subst(P([comb(i,j)*p[i]for i in range(j,p.degree()+1)]),r)
def poles(q):
    for h,k in q.factor()[1]:
        if h.degree()==1:roots=[arb(-h[0]/h[1])]
        else:
            assert h.degree()==2 and h[1]**2>4*h[0]*h[2]
            D=arb(h[1]**2-4*h[0]*h[2]).sqrt()
            roots=[(sgn*D-arb(h[1]))/(2*arb(h[2]))for sgn in (-1,1)]
        for r in roots:
            assert r<0 or r>1
            yield r,int(k)
def li(p,q,u=2,order=4,dps=90):
    """Moments from partial fractions. Coefficients of nu^0..nu^order,
    u is the exponent multiplying nu at the t=0 endpoint.
    """
    with ctx.workdps(dps):
        poly,rem=divmod(p,q)
        moments=[sum((arb(v)*(-u)**j/(n+1)**(j+1)for n,v in enumerate(poly.coeffs())),arb(0))
                 for j in range(order+1)]
        for r,m in poles(q):
            den=[taylor(q,r,j+m)for j in range(m)]
            c=[]
            for j in range(m):
                num=taylor(rem,r,j)-sum((c[j-i]*den[i]for i in range(1,j+1)),arb(0))
                c.append(num/den[0])
            h=[-(-u)**j*(1/r).polylog(j+1) for j in range(order+1)]
            for k in range(1,m+1):
                if k>1:
                    h=[((2-k)*x+(u*h[j-1] if j else -(1-r)**(1-k)))/((k-1)*r)
                       for j,x in enumerate(h)]
                moments=[v+c[m-k]*x for v,x in zip(moments,h)]
        return moments

def weights(A,B,N,K):
    """Beta moments of (2x-1)^n for a jet in nu."""
    if not A and not B:
        return [[arb(0) if n%2 else arb(1)/(n+1)]+[arb(0)]*K for n in range(N)]
    L=Series([0,1],prec=K+1)
    E=Series([0,0]+[(-1)**k*arb(k).zeta()*(A**k+B**k-(A+B)**k)/k for k in range(2,K+1)],prec=K+1)
    s=E.exp()/(1+(A+B)*L)
    prev=Series([0],prec=K+1)
    out=[]
    for n in range(N):
        out.append([s[j]for j in range(K+1)])
        prev,s=s,(n*prev+(A-B)*L*s)/(2+n+(A+B)*L)
    return out
def panels(q,a,u,v):
    factors=[(p,m)for p,m in q.factor()[1]]
    pending=[(F(0),F(1))]
    while pending:
        x,y=pending.pop()
        c=(x+y)/2;h=(y-x)/2
        left=bool(u and x==0);right=bool(v and y==1)
        ds=([h/c] if u and not left else [])+([h/(1-c)] if v and not right else [])+([a*h/(1+a*c)]if v else [])
        if all(4*e<=1 for e in ds):
            t=P([c,h])
            for f,m in factors:
                coeff=f(t).coeffs()
                if 2*sum((2**i*abs(b)for i,b in enumerate(coeff)if i),F(0))>abs(coeff[0]):break
            else:
                yield x,y,left,right,sum(m for f,m in factors)
                continue
        pending.extend([(c,y),(x,c)])

def geometric(p,q,a,u=2,v=2,N=140,order=4,dps=80):
    """Arb jet by dyadic panels, including the analytic truncation bound.
    Returns coefficients of nu^0..nu^order, series-only errors, panel count.
    u,v are nonnegative integers, a>0. There must be no poles on [0,1].
    """
    order=int(order);N=int(N);a=F(a)
    assert u>=0 and v>=0 and a>0 and N>order+1 and q(0) and q(1)
    cap=ctx.cap;ctx.cap=N
    try:
        with ctx.workdps(dps):
            out=[arb(0)for j in range(order+1)]
            tail=arb(0);cache={};n=0
            s=2*max(u,v,1)
            for x,y,left,right,d in panels(q,a,u,v):
                n+=1
                c=(x+y)/2;h=(y-x)/2
                t=P([c,h])
                numer=p(t)
                den=q(t)
                M=sum((abs(t)*2**j for j,t in enumerate(numer.coeffs())),F(0))
                M=M*2**d/abs(den[0])
                R=Series(numer.coeffs(),prec=N)/Series(den.coeffs(),prec=N)
                L0=u*arb(y if left else c).log()+v*arb((1-x if right else 1-c)/(1+a*c)).log()
                Z=Series([L0],prec=N)
                if not left and u:Z+=u*Series([1,h/c],prec=N).log()
                if not right and v:Z+=v*Series([1,-h/(1-c)],prec=N).log()
                if v:Z-=v*Series([1,a*h/(1+a*c)],prec=N).log()
                key=int(left)*u,int(right)*v
                if key not in cache:cache[key]=weights(*key,N,order)
                W=cache[key]

                for i in range(order+1):
                    if i:R=R*Z/i
                    for j in range(i,order+1):
                        out[j]+=arb(y-x)*sum((v0*w[j-i]for v0,w in zip(R.coeffs(),W)),arb(0))
                G=((abs(L0)+(u+2*v)*arb(2).log())/s).exp()
                tail+=arb((y-x)*M)*G*arb.pi()*arb(2)**(1-N)
            bounds=[tail*s**j for j in range(order+1)]
            return [a+arb(0,b.upper())for a,b in zip(out,bounds)],bounds,n
    finally:ctx.cap=cap
def standard():
    return [(1,(1,0)),(1,(1,F(1,2))),(1,(F(1,2),F(1,3)))]
