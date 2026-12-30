"""Positive-mass projective charts and constructive Laurent series for cut moments.
No external polytope package. See derivations/v4toric.md for convergence/order.
The unrestricted nine-dimensional fan can be very expensive. Iterate lazily.
"""
from itertools import combinations,product,permutations
from math import gcd,prod,factorial
from collections import Counter,defaultdict
from functools import lru_cache
from flint import fmpz_mpoly_ctx,fmpz_mat,fmpq as F, fmpq_poly as Poly
from mpmath import mp
from phase_mom3 import ROOT,rat
import time,sys,json
def sectors(r):
    # In column j below the diagonal: 0 precedes the positive diagonal.
    groups=[[p for p in permutations(range(-1,k)) if p.index(-1)<p.index(0)] for k in range(r,0,-1)]
    return product(*groups)
def ctxd(d):
    return fmpz_mpoly_ctx.get(tuple('q%d'%i for i in range(d)))
def chart(n,order,extra=0):
    """The two reference momenta are 0 and 1. Return positive polynomials,
    and a list of powers (P,a,b) for P^(a+b*epsilon) against d log variables."""
    r=n-2
    d=r*(r+3)//2
    C=ctxd(d+extra)
    x=C.gens();one=C.constant(1);zero=C.constant(0)
    v=x[:r];k=r
    w=[(t,2,-2) for t in v]+[(t,1,0) for t in x[r:d]]
    y=[[zero]*r for j in range(r)]
    for j,p in enumerate(order):
        loc={p[0]:zero}
        for a,b in zip(p,p[1:]):
            loc[b]=loc[a]+x[k];k+=1
        for a in range(r-j):y[j+a][j]=loc[a]-loc[-1]
        w.append((y[j][j],1-j,-2))
    assert k==d
    s={(0,1):one}
    for i in range(r):
        s[0,i+2]=v[i]*sum(t*t for t in y[i])
        s[1,i+2]=v[i]
    for i,j in combinations(range(r),2):
        s[i+2,j+2]=v[i]*v[j]*sum((a-b)**2 for a,b in zip(y[i],y[j]))
    return d,x,s,w
def mass(s,m):
    if m<0:return sum(v for (i,j),v in s.items() if -m in (1<<i,1<<j))
    return sum((v for (i,j),v in s.items() if m>>i&1 and m>>j&1),0)
def const(n,e):
    h=1-e;r=n-2
    return (mp.gamma(2*h)/mp.gamma(h))**r*mp.pi**(-mp.mpf(r*(r-1))/4)*prod(2*mp.rgamma(h-mp.mpf(j)/2) for j in range(r))
def dot(p,q):return sum(i*j for i,j in zip(p,q))
def cone(rays,pts):
    # Return sub-cones with one minimal monomial. Divide only where two
    # monomials can compete. Previous inequalities hold on each child.
    if len(pts)<=1:
        yield rays
        return
    work=[(rays,pts)]
    while work:
        R,S=work.pop()
        if len(S)<=1:
            yield R
            continue
        t=[tuple(dot(e,r) for r in R) for e in S]
        low=tuple(map(min,zip(*t)))
        if low in t:
            yield R
            continue
        # Prefer a monomial simultaneously minimal on as many rays as possible.
        i=min(range(len(t)),key=lambda k:sum(a!=b for a,b in zip(t[k],low)))
        j=next(l for l,u in enumerate(t[i]) if u!=low[l])
        k=next(l for l,u in enumerate(t) if u[j]==low[j])
        diff=tuple(a-b for a,b in zip(t[i],t[k]))
        if min(diff)>=0:
            work.append((R,S[:i]+S[i+1:]))
            continue
        # A fixed two-monomial comparison is resolved before changing pairs.
        def split(V,G):
            if min(G)>=0:
                work.append((V,S[:i]+S[i+1:]))
            elif max(G)<=0:
                work.append((V,S[:k]+S[k+1:]))
            else:
                a=G.index(min(G));b=G.index(max(G))
                x=tuple(G[b]*u-G[a]*v for u,v in zip(V[a],V[b]))
                g=gcd(*x)
                m=tuple(z//g for z in x)
                for l in (a,b):split(V[:l]+(m,)+V[l+1:],G[:l]+(0,)+G[l+1:])
        split(R,diff)
def refine(R,supports):
    if not supports:yield R
    else:
        for child in cone(R,supports[0]):yield from refine(child,supports[1:])
def determinant(R):
    return abs(int(fmpz_mat([list(x) for x in R]).det()))
def combined(w):
    # A polynomial can occur with several exponents.
    acc={}
    for p,a,b in w:
        if not a and not b:continue
        t=tuple((tuple(map(int,m)),int(c)) for m,c in p.terms())
        assert t and all(c>0 for m,c in t)
        if t[0][1]==1 and len(t)==1 and sum(t[0][0])==0:continue
        aa,bb=acc.get(t,(0,0))
        acc[t]=aa+a,bb+b
    return [(p,a,b) for p,(a,b) in acc.items() if a or b]
def fan(d,w):
    """d full positive rays, remaining parameters in (0,1)."""
    data=combined(w)
    dim=len(data[0][0][0][0])
    supp=sorted(set(tuple(e for e,c in p) for p,a,b in data if len(p)>1),key=lambda t:(len(t),t))
    for signs in product((-1,1),repeat=d):
        R=tuple(tuple(y*int(j==i) for j in range(dim)) for i,y in enumerate(signs+(1,)*(dim-d)))
        yield from refine(R,supp)
def transform(R,w):
    """Cube form |det R| * prod t^(a+b eps) prod P^(c+d eps) dlog t."""
    d=len(R)
    A=[0]*d;B=[0]*d
    factors=[]
    for p,a,b in combined(w):
        tab=[(tuple(dot(e,r) for r in R),c) for e,c in p]
        m=min(e for e,c in tab)
        assert all(all(i>=j for i,j in zip(e,m)) for e,c in tab)
        for i,j in enumerate(m):A[i]+=a*j;B[i]+=b*j
        if len(tab)>1 or tab[0][1]!=1:
            factors.append(({tuple(i-j for i,j in zip(e,m)):c for e,c in tab},a,b))
    assert all(v<0 or (v==0 and u>0) for u,v in zip(A,B)),(A,B)
    return determinant(R),tuple(A),tuple(B),factors
def tree(n,order,k,ext=(),num=(),pair=(0,1),measure=True):
    """Raw dPi_n * product(s^num)/den * x_i x_j/2 z_ij^k.
    Insert 1/2 separately when measure=True. Num in lexical edge order.
    """
    d,x,s,w=chart(n,order)
    return d,w+kin(n,s,k,ext,num,pair,measure)
def kin(n,s,k,ext,num,pair,measure):
    S=sum(s.values());w=[(S,-n+len(ext)-sum(num),n)]
    for e,j in zip(combinations(range(n),2),num):
        if j:w.append((s[e],j,0))
    for m in ext:w.append((mass(s,m),-1,0))
    if measure:
        i,j=sorted(pair)
        w.extend([(S,k-2,0),(s[i,j],k,0),(mass(s,-(1<<i)),1-k,0),(mass(s,-(1<<j)),1-k,0)])
    return w
def loop(order,k,ext,num,masks,E,m,primary,pair=(0,1),measure=True):
    """Single term AFTER a Laplacian, including shifted monomial and powers.
    Insert (-1)^sum(E[1:]), 1/m!, Gamma and cos outside. E=(u,v1,...,v4).
    """
    N=len(masks);d,x,s,w=chart(4,order,N-1)
    t=list(x[d:]);t.insert(primary,x[0]**0)
    W=sum(t)
    S=sum(s.values())
    f=sum(t[i]*t[j]*mass(s,masks[i]^masks[j]) for i,j in combinations(range(N),2))
    if not f:raise ValueError('scaleless')
    r=N-2-m
    # F = f/(Sigma W^2). T = sum_i t_i Q_i / W
    u=E[0];b=sum(E[1:])
    w.extend(kin(4,s,k,ext,num,pair,measure))
    w.extend((a,1,0) for a in x[d:])
    w.extend([(W,2*r-N-2*u-b,2),(S,r-u-b,1),(f,-r,-1)])
    L=[sum(a for a,q in zip(t,masks) if q>>i&1) for i in range(4)]
    if u:w.append((sum(val*L[i]*L[j] for (i,j),val in s.items()),u,0))
    for i,p in enumerate(E[1:]):
        if p:w.append((sum(val*L[j+l-i] for (j,l),val in s.items() if i in (j,l)),p,0))
    if any(not v for v,a,b in w):return d,None
    return d,w
