"""Bounded Laurent evaluation of the analytic four-moment subfamilies.

Every jet remembers a *lower* valuation, including during exact cancellations.
A final assertion checks that no omitted term can enter b^-2. This avoids
forming high-degree b rational functions for products of contiguous shifts.
"""
if __name__=='__main__':
    import v20rfseven_guard as guard
    guard.install(950)
from v20rpair_free import rows,local,central,periods,normalize,snapshot
from v20rpair_unshift import gauss,shift
from v20rvjet_rat import reg,R,b
from flint import ctx,fmpq_series as Series
from collections import defaultdict,Counter
from functools import lru_cache
from math import comb
import sympy as sp,time,sys
DEPTH=24
ctx.cap=max(ctx.cap,DEPTH)
offset=[Series([0]*i+[1],prec=DEPTH)for i in range(DEPTH)]
def series(w):
    if not w:return None
    def parts(v):
        z=v.coeffs()
        j=next(i for i,x in enumerate(z)if x)
        return j,Series(z[j:j+DEPTH],prec=DEPTH)
    a,y=parts(w.u);d,q=parts(w.v)
    return a-d,y/q
def add(a,b):
    if a is None:return b
    if b is None:return a
    if a[0]>b[0]:a,b=b,a
    d=b[0]-a[0]
    if d>=DEPTH:return a
    return a[0],a[1]+(b[1]*offset[d]if d else b[1])
def mul(a,b):
    if a is not None and b is not None:
        return a[0]+b[0],a[1]*b[1]
@lru_cache(None)
def poly(a,d,c,lam):
    H=gauss(a,d,c,lam)
    out={}
    for f in (0,1):
        m0=min((m for n,m,k in H if k==f),default=0)
        for (n,m,k),v in H.items():
            if k!=f:continue
            s=series(v)
            for j in range(m-m0+1):
                p=n+j,m0,f
                out[p]=add(out.get(p),(s[0],s[1]*(comb(m-m0,j)*(-1)**j)))
    return out
@lru_cache(None)
def axis(n,m,q):
    return tuple(series(x/b) for x in shift(n,m)[q])
def value(K):
    W=periods();T=defaultdict(list)
    for (g,j),q in K.items():
        if q is None:continue
        n,z=q
        assert n+z.prec>=-1,(n,z.prec)
        for k,a in enumerate(z.coeffs()):
            t=n+k
            if t>-2:break
            if not a:continue
            assert t>=-8,(g,j,t)
            for u in range(-1-t):
                f=reg(g)
                v=f[u]if j<0 else sum(f[i]*W[j][u-i]for i in range(u+1))
                if v:T[t+u].append(sp.Rational(str(a))*v)
    out={k:sp.expand(sum(z))for k,z in T.items()}
    assert all(not x for k,x in out.items()if k<-6)
    return {k:x for k,x in out.items()if x}
def reduce(A):
    V={};H={}
    for (g,core),x in A.items():
        if not x:continue
        z=series(x)
        if core is None:
            V[g,-1]=add(V.get((g,-1)),z)
            continue
        s,t,a,d,c,u,e,v=core
        C0=poly(a,d,c,1);C1=poly(u,e,v,4)
        for (n,m,f),q in C0.items():
            z0=mul(z,q)
            for (k,l,h),w in C1.items():
                key=g,s+n+k,t-1+m+l-f-h,f+2*h
                H[key]=add(H.get(key),mul(z0,w))
    for (g,n,m,q),z in H.items():
        for j,y in enumerate(axis(n,m,q)):
            V[g,j]=add(V.get((g,j)),mul(z,y))
    return value(V)
def direct(P):
    groups=defaultdict(lambda:defaultdict(R))
    for (E,m,c,n0),v in rows().items():
        if P<n0:continue
        for K,x in local(E,m).items():
            if P<n0+K[2]:continue
            f,g,core=central(P,n0,K)
            groups[c,int(bool(K[13]))][g,core]+=f*(v*x)
    return {k:reduce(A)for k,A in groups.items()}
def run(n):
    Y={};A={};t0=time.time()
    for j in range(1,n+1):
        Y[j]=direct(j);A[j]=normalize(Y,j)
        print(j,'A',A[j],round(time.time()-t0,2),flush=True)
        snapshot('series',Y,A)
if __name__=='__main__':run(int(sys.argv[1]))
