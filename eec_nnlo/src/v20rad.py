"""Exact projection of singular divisors for Euler integrals in punctured angle domains."""
from v20rfseven_guard import install
if __name__=='__main__':install(930)
from v20mfan import base
from v20input import getlines,results
from flint import fmpz_mpoly_ctx,ctx
from collections import Counter
from math import prod,comb
from functools import lru_cache
from itertools import combinations
import time,sys,json
ctx.threads=1
def key(f):
    return tuple((tuple(map(int,d)),int(x))for d,x in f.terms())
@lru_cache(20000)
def poly(p):
    return arena(len(p[0][0])).from_dict(dict(p))
@lru_cache(None)
def arena(n):return fmpz_mpoly_ctx.get(tuple('v'+str(j)for j in range(n)))
@lru_cache(30000)
def degrees(p):return tuple(map(max,zip(*(d for d,c in p))))
@lru_cache(30000)
def factors(P):
    f=poly(P)
    return frozenset(key(q if q.leading_coefficient()>0 else -q)for q,h in f.factor()[1]if len(q)>1)
def split(P,i):
    # Leading and constant coefficients. Non-coordinate irreducible P has nonzero constant.
    f=poly(P);g=f.context().gens()[i]
    l=degrees(P)[i]
    a=f.subs({str(g):0})
    if l==1:u=(f-a)//g
    else:u=arena(len(degrees(P))).from_dict({d[:i]+(0,)+d[i+1:]:c for d,c in P if d[i]==l})
    return a,u
class Heavy(Exception):pass
@lru_cache(12000)
def discriminate(p,i):
    f=poly(p)
    a,u=split(p,i)
    D=factors(key(a))|factors(key(u))
    if degrees(p)[i]>=2:
        F=f.discriminant(i)
        assert F
        if len(F)>20000:raise Heavy
        D|=factors(key(F))
    return D
@lru_cache(28000)
def cross(p,q,i):
    a,b=degrees(p)[i],degrees(q)[i]
    if len(p)*len(q)*a*b>3000000 or a*b>30:raise Heavy
    if a==b==1:
        c,d=split(p,i);e,f=split(q,i);A=c*f-d*e
    else:A=poly(p).resultant(poly(q),i)
    assert A
    if len(A)>20000:raise Heavy
    return factors(key(A))
def project(K,i,cap=38):
    use=sorted(p for p in K if degrees(p)[i]>0)
    H=K.difference(use)
    if len(use)>cap:raise Heavy
    for p in use:
        H|=discriminate(p,i)
        if len(H)>cap:raise Heavy
    for p,q in combinations(use,2):
        H|=cross(p,q,i)
        if len(H)>cap:raise Heavy
    return H
def cost(K,i):
    v=[(degrees(p)[i],len(p))for p in K if degrees(p)[i]>0]
    if not v:return (0,0,0)
    return max(a for a,b in v),sum(a for a,b in v),sum(a*b for a,b in v)
def seed(cut,e,m):
    P=base(cut,e,m)
    pivot=2 if cut=='RR'else 1
    n=len(P[0].context().gens())-1
    axes=[pivot]+[j for j in range(n)if j!=pivot]
    K=frozenset()
    for f in P:
        q=arena(n).from_dict({tuple(int(d[j])for j in axes):int(a)for d,a in f.terms()})
        assert q
        K|=factors(key(q))
    return K,tuple(range(1,n))
def roots(K):
    out=[]
    for p in K:
        assert not any(degrees(p)[1:])
        v=[0]*(degrees(p)[0]+1)
        for d,c in p:v[d[0]]=c
        if v[0]<0:v=[-h for h in v]
        out.append(tuple(v))
    return tuple(sorted(out))
def greedy(K,axes,verbose=False):
    plan=[]
    while axes:
        i=min(axes,key=lambda j:cost(K,j))
        if verbose:print(i,len(K),cost(K,i),max(map(len,K),default=0),flush=True)
        plan.append(i)
        K=project(K,i)
        axes=tuple(j for j in axes if j!=i)
    return plan,roots(K)
def run(cut,ids=None):
    t0=time.monotonic();d=Counter()
    ids=None if not ids else set(ids)
    for i,(e,m,_)in enumerate(getlines('M'+cut)):
        if ids and i not in ids:continue
        try:
            K,ax=seed(cut,e,m)
            p,t=greedy(K,ax,ids is not None)
        except Heavy:p,t=None,None
        d[t]+=1
        if ids or not i%20:print(i,p,t,round(time.monotonic()-t0,2),flush=True)
    for k,n in d.most_common(16):print(n,k)
if __name__=='__main__':run(sys.argv[1],list(map(int,sys.argv[2:])))

