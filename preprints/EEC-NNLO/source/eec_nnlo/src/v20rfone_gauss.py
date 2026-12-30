"""Arbitrary integer shifts of beta functions and repeated transverse Gauss poles."""
from math import comb,prod
from flint import fmpq as Q,fmpq_series as Rat,ctx
from functools import lru_cache
from collections import defaultdict
import sympy as sy
from v20jetpair_exact import integ,basis
from v20jetone_exact import mult
cap=7
ctx.cap=max(ctx.cap,cap)
def R(a=0):return Rat([a],prec=cap)
def Z():return R()
b=Rat([0,1],prec=cap)
def choose(n,k):return comb(n,k) if n>=0 else (-1)**k*comb(k-n-1,k)
def rising(a,k):return prod((a+i for i in range(k)),start=R(1))
@lru_cache(None)
def betashift(i,P,j,S):
    def shift(m,p):
        if m>=1:return 1,rising(1+p*b,m-1)*p
        return 0,R(1)/rising(m+p*b,-m)
    a,A=shift(i,P);c,C=shift(j,S);e,E=shift(i+j,P+S)
    assert a+c>=e
    return A*C/E*b**(a+c-e)
@lru_cache(None)
def beta(i,P,j,S):return betashift(i,P,j,S)*Q(P+S,P*S)

@lru_cache(None)
def shifted(i,P,j,S,n=1):
    """b F^n_{i+Pb,j+Sb} divided by g_P g_S / g_(P+S).
    Keys are powers of y,1-y and basis index (1,G), respectively.
    """
    out=defaultdict(Z)
    if n>1:
        for (u,v,k),w in shifted(i,P,j,S,n-1).items():
            W=w/(n-1)
            out[u,v,k]+=(n-1+u)*W
            out[u+1,v-1,k]-=v*W
            if k:
                out[u,v,0]+=b*(P+S)*W
                out[u,v,1]-=b*(P+S)*W
                out[u+1,v-1,0]+=b*(P+S)*W
                out[u+1,v-1,1]-=b*S*W
    elif n==0:out[0,0,0]=beta(i,P,j,S)
    elif j>1:
        for m in range(j):
            for key,w in shifted(i+m,P,1,S).items():out[key]+=(-1)**m*comb(j-1,m)*w
    elif j<1:
        out[0,-1,0]+=beta(i,P,j,S)
        for (u,v,k),w in shifted(i,P,j+1,S).items():out[u+1,v-1,k]-=w
    elif i>0:
        out[-1,0,0]-=beta(i-1,P,j,S)
        for (u,v,k),w in shifted(i-1,P,j,S).items():out[u-1,v,k]+=w
    elif i<0:
        out[0,0,0]+=beta(i,P,j,S)
        for (u,v,k),w in shifted(i+1,P,j,S).items():out[u+1,v,k]+=w
    else:out[0,0,1]=R(Q(1,P))
    return {k:v for k,v in out.items()if v}
@lru_cache(None)
def expand(i,T,j,S,G):
    if not G:return {None:beta(i,T,j,S)}
    A=tuple((P,Q_)for a,P,d,Q_,n in G)
    V={(i-1,j-1,0):R(1)}
    for f in G:
        W=defaultdict(Z)
        for (u,v,k),w in shifted(*f).items():
            for (x,y,l),z in V.items():W[u+x,v+y,k+2*l]+=w*z
        V=W
    return {(T,S,A,u,v,k):w for (u,v,k),w in V.items()if w}

@lru_cache(None)
def moments(T,S,A,u,v):
    # b times the outer integral, with arbitrary integer powers.
    if not v:return integ(T,S,A,u)
    if u<0 and v<0:
        L=moments(T,S,A,u+1,v);H=moments(T,S,A,u,v+1)
        return [x+y for x,y in zip(L,H)]
    if v>0:
        L=moments(T,S,A,u,v-1);H=moments(T,S,A,u+1,v-1)
        return [x-y for x,y in zip(L,H)]
    if u>0:
        L=moments(T,S,A,u-1,v);H=moments(T,S,A,u-1,v+1)
        return [x-y for x,y in zip(L,H)]
    assert u==0 and v<0
    M,B=basis(T,S,A)
    if v==-1:
        V=B.inv()*M
        return [(V*x).applyfunc(sy.expand)for x in integ(T,S,A,-1)]
    L=moments(T,S,A,0,v+1)
    out=[]
    for i,t in enumerate(L):
        z=(v+2)*t
        if i:z+=(M+B)*L[i-1]-B*out[-1]
        out.append((z/(v+1)).applyfunc(sy.expand))
    return out

def terms(weights,n):
    """Grouped linear combinations. The y-only case (key None) is beta-normalized."""
    out=[sy.S.Zero]*(n+1)
    for key,p in weights.items():
        if not p:continue
        if key is None:
            for j in range(n+1):out[j]+=sy.Rational(str(p[j]))
            continue
        v=moments(*key[:-1])
        for j,c in enumerate(p.coeffs()[:n+1]):
            if c:
                c=sy.Rational(str(c))
                for k in range(n-j+1):out[j+k]+=v[k][key[-1]]*c
    return list(map(sy.expand,out))

