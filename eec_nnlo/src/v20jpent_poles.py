"""Leading Mellin poles. Euler parameter t=c/(1+c) with t^(sigma*b-1)/(1-t*p/(1-f))."""
from v20jric_p import rows
from v20ab_rrfan import refine,standard,dot
from itertools import product
from functools import lru_cache
from flint import fmpq_mpoly_ctx, fmpq as Q
from math import prod
ctx=fmpq_mpoly_ctx.get(('X','Y','a','d','h','c'))
X,Y,a,d,h,c=ctx.gens()
S=1+X+Y
H=1+h
V=1+c
C=(1+a)*V+h
U=H*X+Y
D=C*U+H*V
L=C*Y+H*V
P=[X,Y,S,a,U,D,L,d,h,c,1+X,d*S+a,1+d+a,V]
N=6
def getpolys(j):return [k for k in range(len(P))if k!=6 or not j]
supports=[tuple(tuple(map(int,m))for m,c0 in p.terms())for p in P]
@lru_cache(None)
def weights(v):return tuple(min(dot(m,v)for m in a)for a in supports)
@lru_cache(None)
def angle(j,v):return dot(weights(v),[4 if j else 1,4,-8,0,-3 if j else 0,2,0 if j else -3,1,0,-2 if j else 1,0,0,-2,0])
def trim(S):
    return tuple(m for m in S if not any(all(x<=y for x,y in zip(h,m))and h!=m for h in S))
@lru_cache(None)
def signs(M,bits):
    return tuple(tuple(x*b for x,b in zip(v,bits))for v in M)
def fans(j):
    for bits in product([1,-1],repeat=6):
        fs=[trim(signs(supports[i],bits))for i in getpolys(j)]
        cones=[standard(6)]
        for f in sorted(set(fs),key=lambda x:(len(x),x)):
            if len(f)>1:cones=[K for M in cones for K in refine(f,M)]
        for M in cones:yield signs(M,bits)
def terms(j):
    for pw,v in rows(j).items():
        z=v.series(1)
        if not z:continue
        i,k,w,l,u,m,y=pw
        yield (i+1,k+1,w,l+1,u,m,y,0,1,0,-1,-1,1,-1-m-y),Q(str(z.get(0,0))),Q(str(z.get(1,0)))
@lru_cache(None)
def aggregate(j):
    ts=list(terms(j))
    w0=tuple(min(a)for a in zip(*(w for w,_,_ in ts)))
    g0=ctx.constant(0);g1=ctx.constant(0)
    for w,c0,c1 in ts:
        f=prod((t**(m-n)for t,m,n in zip(P,w,w0)),start=ctx.constant(1))
        g0+=c0*f;g1+=c1*f
    return w0,g0,g1
