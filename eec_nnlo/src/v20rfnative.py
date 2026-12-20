"""Uncoupled W-free 012 x 023 angular moments of arbitrary rank.
All rational weights are power series in b. The prefactor (1-b)^(-1)
is extracted, as in v20jetmix. The other universal factors are unchanged.
"""
from collections import Counter,defaultdict
from functools import lru_cache
from itertools import product
from math import comb
from flint import fmpq as Q, fmpq_mpoly_ctx as Ring
from v20jetmix_reduce import Rat,cap
from v20rfour import degree,group_rows
from v20input import colors,results

def series(a=0):
    return Rat([a],prec=cap)

b=Rat([0,1],prec=cap)
one,den=series(1),1-b
def clean(T):
    return {k:v for k,v in T.items() if v}
def inc(k,h):
    return tuple(i+j for i,j in zip(k,h))
def scale(k,m):
    return tuple(i*m for i in k)
def displace(T,A,H=(),v=1):
    for k,w in A.items():T[inc(k,H) if H else k]+=v*w

@lru_cache(None)
def ratio(j,offset):
    # <cos^(2j)> in a subspace of dimension offset + 2b.
    if not j:return one
    return (2*j-1)*ratio(j-1,offset)/(offset+2*j-2+2*b)

r=Ring.get(('D','E','L','M'))
D,E,L,M=r.gens()
F=1+D*L-(1+D-E)*(1+L-M)/2
V=(4*D-(1+D-E)**2)*(4*L-(1+L-M)**2)/4

@lru_cache(None)
def sphere(n):
    assert n>=0
    T=defaultdict(series)
    for j in range(n//2+1):
        w=comb(n,2*j)*ratio(j,1)
        for key,z in (F**(n-2*j)*V**j).terms():
            T[tuple(map(int,key))]+=w*z
    return clean(T)

@lru_cache(None)
def tensor(d):
    a,l,e,n,k=d
    return {(-a-l-k-i,e+j,l+u,k+v):w
            for (i,j,u,v),w in sphere(n).items()}

@lru_cache(None)
def leg(l,k):
    """Orientation, t, Y, S, 1+S, S+A. Conventions of v20jetind.leg."""
    assert l>=-1 and k>=-1 and (l,k)!=(-1,-1)
    if l==-1:return {(-i,v,u,s,h,g):z for (i,u,v,s,h,g),z in leg(k,l).items()}
    if k==-1:
        if l==0:return {(1,-1,0,0,0,-1):one}
        # t L = -Y M - t Y/S, up to a single-centre scaleless integral.
        T=defaultdict(series)
        displace(T,leg(l-1,0),(0,-1,1,0,0,0),-1)
        displace(T,leg(l-1,-1),(0,0,1,-1,0,0),-1)
        return clean(T)
    # w=Y uhat+a. Modulo a scaleless integral a^2=-mu, with
    # mu=t Y (1+S)/S. Angular averaging in all 2+2b dimensions.
    T=defaultdict(series)
    for i,j in product(range(l+1),range(k+1)):
        if (i+j)%2:continue
        h=(i+j)//2
        coeff=-comb(l,i)*comb(k,j)*2**(i+j)*(-1)**j*ratio(h,2)
        for u,v in product(range(l-i+1),range(k-j+1)):
            p=h+u+v
            T[0,p+2*(k-j-v)+j,p+2*(l-i-u)+i,-1-p,p,0]+=(
                coeff*comb(l-i,u)*comb(k-j,v)*(-1)**p)
    return clean(T)

# Index followed by powers of t, Y, R, t+R, Y+R.
C=(0,0,-1,1,-1,0)
z=(0,0,1,1,-1,0)
p=(0,0,-1,1,0,0)
k=(0,-1,0,1,0,0)
@lru_cache(None)
def massless(m):
    if m==1:return den
    if m==0:return den/3
    if m>1:return massless(m-1)*(m-1-3*b)/(m-1-b)
    return massless(m+1)*(m-b)/(m-3*b)

@lru_cache(None)
def first(m,e):
    T=defaultdict(series)
    if e>0:
        # An E power removes Q; the other terms have no external scale.
        displace(T,first(m-1,e-1),scale(k,-1),-1)
        displace(T,first(m,e-1),inc(p,scale(k,-1)),-1)
    elif e==-1:
        if m==0:return {(i,0,1,0,0,-1):den for i in (1,3)}
        if m>0:
            T[inc((0,)*6,scale(p,-1))]+=massless(m)
            displace(T,first(m-1,-1),scale(p,-1),-1)
            displace(T,first(m,0),inc(k,scale(p,-1)),-1)
        else:
            T[(0,)*6]+=massless(m+1)
            displace(T,first(m+1,-1),p,-1)
            displace(T,first(m+1,0),k,-1)
    else:
        assert e==0
        if m==0:return {(1,1,0,0,-1,0):den}
        if m==1:return {(2,1,1,-1,0,0):den}
        # Three-term Gauss contiguous relation, solved in either direction.
        if m>1:
            a=m-1
            lag=-1
            h=(1+4*b-2*a)/(a-b)
            g=(1+3*b-a)/(a-b)
        else:
            a=m+1
            lag=1
            h=(1+4*b-2*a)/(a-1-3*b)
            g=(b-a)/(a-1-3*b)
        d=scale(C,lag)
        displace(T,first(a,0),d,h)
        displace(T,first(a,0),inc(d,z),-2*h)
        displace(T,first(m+2*lag,0),scale(d,2),g)
    return clean(T)

@lru_cache(None)
def kernel(d):
    T=defaultdict(series)
    for (m,e,l,k),g in tensor(d).items():
        for ((i,t,y,r,f,q),w),((j,v,u,s,h,L),x)in product(first(m,e).items(),leg(l,k).items()):
            key=(t+v,y+u,r,0,f,q,s,h,L,0)
            T[j<0,2*i+abs(j),key]+=w*g*x
    return clean(T)

def project(rows):
    """Rows are (group_label, color, X, D, J, degree, b-series).
    A descendant may carry a different degree from the original numerator.
    """
    T=defaultdict(series)
    for tag,c,X,d,J,deg,w in rows:
        a,r,y,s=X
        assert set(J)<={7,13}
        H=(a+1,y,r+2,-J.count(7),0,0,s+1,-J.count(13),0,deg-5)
        for (o,i,K),v in kernel(tuple(d)).items():
            T[o,(tag,c),i,inc(K,H)]+=v*w
    return clean(T)

def pack(I,J,P):
    rows=defaultdict(series)
    for c,j,x,d,n,q in P:
        rows[c,tuple(x),tuple(d)]+=Rat([0]*j+[Q(n,q)],prec=cap)
    for (c,x,d),w in rows.items():
        if w:yield J,c,x,d,J,degree(I,J,x),w

def native(N=1):
    if N==0:
        from v20jet4 import series as src
        data=src()
    else:data=group_rows(N)
    for I,J,P in data:
        if tuple(I)==(7,13):yield tuple(J),P
        if tuple(I)>(7,13):break

if __name__=='__main__':
    from time import monotonic
    t=monotonic()
    for J,P in native():
        T=project(pack((7,13),J,P))
        print(J,len(P),len(T),min(k[1] for o,_,i,k in T),round(monotonic()-t,2),flush=True)

