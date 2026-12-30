"""Fixed x,y angular Taylor at z=0, used in both k=0 RV lanes.

m=1-x-y, c=1-t. delta=2 sqrt(Z(1-Z)tc) cos(phi),
Z=z(m+zxy)/((1-zx)(1-zy)).
shift and average use monomials x,y,m,t,c.
fact and base use x,y,m,t,c,P,1-x,1-y with P=x+y.
Returned dictionaries are cached and must not be mutated.
"""
from collections import defaultdict
from functools import lru_cache
from math import comb
from v20rvjet_rat import Q,R,b

base={5:(1,0,0,1,0,0,0,0),9:(1,0,0,0,1,0,0,0),
      6:(0,1,0,1,0,0,0,0),10:(0,1,0,0,1,0,0,0),
      7:(0,0,0,1,0,1,0,0),11:(0,0,0,0,1,1,0,0),
      12:(0,0,1,0,0,0,0,0),13:(0,0,0,0,0,0,0,1),
      14:(0,0,0,0,0,0,1,0),15:(0,)*8}

@lru_cache(None)
def shift(mask,n,d):
    """Coefficient of z^n delta^d in the physical invariant of mask."""
    if n<0 or d<0 or d>1:return {}
    if mask in (13,14,15):
        if n or d:return {}
        a={(0,)*5:1}
        if mask!=15:a[int(mask==14),int(mask==13),0,0,0]=-1
        return a
    if mask.bit_count()>2:
        v=defaultdict(int)
        for m in (3,5,6,9,10,12):
            if mask&m==m:
                for u,w in shift(m,n,d).items():v[u]+=w
        return {u:w for u,w in v.items()if w}
    if mask.bit_count()<2:return {}
    if mask==3:return {(1,1,0,0,0):1}if (n,d)==(1,0)else {}
    if mask==12:return {(n,n,1-n,0,0):1}if not d and n<=1 else {}
    first=bool(mask&1)
    sign=1 if mask&4 else -1
    i,j=int(sign==1),int(sign==-1)
    if d:
        return {(n,1,0,0,0):sign*(-1)**n}if not first and n<=1 else {}
    v=defaultdict(int)
    if n<=1:v[(1,n,0,i,j)if first else (n,1,0,i,j)]+=(-1)**n
    if not first and n:
        # y(1-zx) Z = z y (m+zxy)/(1-zy)
        for a in range(min(2,n)):
            v[a,n,1-a,j,i]+=1
            v[a,n,1-a,i,j]-=1
    return {u:w for u,w in v.items()if w}

@lru_cache(None)
def binom(i,j,n):
    if n<0:return R()
    if not n:return R(1)
    return binom(i,j,n-1)*(i+1-n+j*b)/n

@lru_cache(None)
def average(n,d):
    """[z^n] <delta^d> (1-z)^b (1+zxy/m)^b."""
    if d<0 or d%2 or n<d//2:return {}
    k=d//2
    scale=R(1)
    for j in range(k):scale*=2*(2*j+1)/(1+j+b)
    out=defaultdict(R)
    # Z(1-Z)=z(m+zxy)(1-z)/[(1-zx)(1-zy)]^2
    for a in range(n-k+1):
        for q in range(n-k-a+1):
            r=n-k-a-q
            coeff=scale*binom(k,1,a)*binom(k,1,q)*(-1)**q
            if not k and r:continue
            for i in range(r+1):
                v=comb(2*k+i-1,i)*comb(2*k+r-i-1,r-i)if k else 1
                out[a+i,a+r-i,k-a,k,k]+=coeff*v
    return {p:v for p,v in out.items()if v}

@lru_cache(None)
def fact(mask,i,j,n,d):
    """[z^n delta^d] (T_mask/T_mask(0,0))^(i+jb), T3 must be split off."""
    assert mask in base
    if n<0 or d<0:return {}
    if not n and not d:return {(0,)*8:R(1)}
    if mask>=13:return {}
    m=base[mask];out=defaultdict(R)
    # Euler operator z d/dz + delta d/ddelta applied to the power.
    for a in range(n+1):
        for r in range(min(1,d)+1):
            if not a+r:continue
            terms=shift(mask,a,r)
            if not terms:continue
            coeff=((i+1+j*b)*(a+r)-n-d)/(n+d)
            if not coeff:continue
            for e,w in fact(mask,i,j,n-a,d-r).items():
                for t,v in terms.items():
                    p=tuple(x+y-z for x,y,z in zip(e,t+(0,)*3,m))
                    out[p]+=coeff*w*v
    return {p:v for p,v in out.items()if v}
