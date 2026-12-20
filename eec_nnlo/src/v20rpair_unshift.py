"""Four universal periods and rational shifts of the unshifted m=2 subfamilies."""
from functools import lru_cache
from v20rvjet_rat import R,b,gamma,reg
from collections import defaultdict
from math import prod
import sympy as sp
A=((1,0,0,0),(1,0,0,0),(4,0,-3,0),(0,4,1,-4))
B=(4,2,5,3)
AB=tuple(tuple(x+(i==j)*B[i]for j,x in enumerate(row))for i,row in enumerate(A))
Bmat=tuple(tuple(x-y for x,y in zip(row,t))for row,t in zip(AB,A))
unit=tuple(tuple(R(int(i==j))for j in range(4))for i in range(4))
@lru_cache(None)
def periods():
    from v20rvjet_period import moments
    data=moments(sp.Matrix(A),sp.diag(*B),[sp.ones(4,1)]+[sp.zeros(4,1)]*6)
    W=[[v[i,0] for v in data] for i in range(4)]
    assert W[0]==reg(gamma([(1,1),(1,4)],[(1,5)])[1])
    return W
def transform(X,q,D,r,E):
    # Solve (q+bD)Y = (r+bE)X.
    Y=[]
    for i in range(4):
        row=[]
        for j in range(4):
            if j>i:
                row.append(R());continue
            y=X[i][j]*(r+E[i][i]*b)
            for k in range(j,i):
                if E[i][k]:y+=b*X[k][j]*E[i][k]
                if D[i][k]:y-=b*Y[k][j]*D[i][k]
            row.append(y/(q+D[i][i]*b))
        Y.append(tuple(row))
    return tuple(Y)
@lru_cache(None)
def shift(n,m):
    if m>0:return transform(shift(n,m-1),n+m,AB,m,Bmat)
    if m<0:return transform(shift(n,m+1),m+1,Bmat,n+m+1,AB)
    if n>0:return transform(shift(n-1,m),n,AB,n-1,A)
    if n<0:return transform(shift(n+1,m),n,A,n+1,AB)
    return unit
def linear(M,a,i,j,c,h,k):
    # new = a t^i (1-t)^j old + c t^h (1-t)^k
    N={(p+i,q+j,f):a*v for (p,q,f),v in M.items()}
    N[h,k,0]=N.get((h,k,0),R())+c
    return {y:x for y,x in N.items()if x}
@lru_cache(None)
def gauss(a,d,c,lam):
    # 2F1(a+3b,d;c+lam*b;t), lam=1 or 4.
    # Keys n,m,h stand for t^n (1-t)^m G_lam(t)^h.
    if d==0:return {(0,0,0):R(1)}
    assert d>=1 and lam in (1,4)
    N={(0,0,1):R(1)}
    x,y=1+3*b,1+lam*b
    for _ in range(1,a):
        N=linear(N,(x+1-y)/x,0,-1,(y-1)/x,0,-1);x+=1
    for _ in range(a,1):
        N=linear(N,(x-1)/(x-y),0,1,(1-y)/(x-y),0,0);x-=1
    for _ in range(1,c):
        N=linear(N,y/(x-y),-1,1,-y/(x-y),-1,0);y+=1
    for _ in range(c,1):
        N=linear(N,(x+1-y)/(y-1),1,-1,R(1),0,-1);y-=1
    for j in range(1,d):
        M=defaultdict(R)
        for (n,m,f),v in N.items():
            v=v/j
            M[n,m,f]+=v*(n+j)
            if m:M[n+1,m-1,f]-=v*m
            if f:
                M[n+1,m-1,1]+=v*(1+3*b)
                M[n,m-1,1]-=v*lam*b
                M[n,m-1,0]+=v*lam*b
        N={k:z for k,z in M.items()if z}
    return N
@lru_cache(None)
def integrals(s,t,a,d,c,u,e,v):
    # t0^(s+b-1) (1-t0)^(t+4b-1) times two Gauss functions.
    # The periods are normalised with one extra b.
    M=defaultdict(R)
    for (n,m,f),x in gauss(a,d,c,1).items():
        for (j,k,g),y in gauss(u,e,v,4).items():
            M[s+n+j,t-1+m+k-f-g,f+2*g]+=x*y
    D=[R()for _ in range(4)]
    for (n,m,q),z in M.items():
        if not z:continue
        for j,x in enumerate(shift(n,m)[q]):
            if x:D[j]+=x*z
    return tuple(x/b for x in D)
