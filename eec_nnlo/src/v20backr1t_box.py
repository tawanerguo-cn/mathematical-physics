"""Collinear X residue. Four-component logarithmic system for the one-mass box."""
from v20rfseven_guard import install,usage
if __name__=='__main__':install(885)
from v20rayform import *
from functools import cache
from math import prod
from v20input import results
from collections import defaultdict,Counter
import sympy as sp
T,X=ring().gens()[:2]
P=1+T;QX=1+X
W=P*QX
mass=(X*P,T,T**0)
smooth=(1+T+X*T,1+X+T)
def basis(i,j):
    A=zero(4);A[i,j]=1
    return A
def connection(index,q,extra=(1,1),flip=False):
    D={}
    def assign(f,m,v):
        for k,w in facts(f):
            if k not in D:D[k]=zero(4)
            D[k]+=m*(v*w)
    def dlog(m,f,k=1):
        assign(f,m,k);assign(W,m,-k)
    M=(basis(0,0),basis(0,1),basis(0,2),basis(0,3))
    K,A,B,U=M
    m0=(P,X*T,X)if flip else mass
    sm=(X+X*T+T,1+X+X*T)if flip else smooth
    a,d=[m for j,m in enumerate(m0)if j!=index];c=m0[index]
    for h in (a,d,c):dlog(eye(4),h,q-1)
    dlog(K+basis(1,1),a);dlog(K+basis(2,2),d)
    dlog(A+B-U-K,c)
    dlog(U-A,W-a);dlog(U-B,W-d)
    for r,p in zip(sm,extra):
        if p:assign(r,zero(4),1)
    return D
def seed(index,Z,flip=False):
    C=join(*[Z.base]*4)
    if index==(0 if flip else 2):
        C[0,1]=Q(1,6);C[0,3]=Q(7,360)
    return C
@cache
def mz(N):
    return MZV(N)
def other(L,index,q,N=5,extra=(1,1)):
    M=Stage(connection(index,q,extra,True),(0,1))
    Z=mz(N)
    C=M.boundary(seed(index,Z,True),Z)
    assert not M.r0 and not M.r1
    ordering=[]
    for k in L.keys:
        d=deg(k)[1]
        part=ring().from_dict({(e[0],d-e[1],*e[2:]):c for e,c in k})
        j=M.keys.index(fkey(part))
        ordering.extend(range(4*j,4*j+4))
    C=rows(C,ordering)
    E=L.E
    C0=(E.transpose()*E).inv()*E.transpose()*C
    assert E*C0==C
    return C0
def setup(index,q,N=5,extra=(1,1),reverse=False,show=False):
    Z=mz(N)
    D=connection(index,q,extra)
    order=(1,0)if reverse else (0,1)
    L=Stage(D,order)
    C=seed(index,Z)
    if show:print('first',index,q,[str(pp(k))for k in D],L.flags,flush=True)
    assert L.r0==L.r1==0
    E,V=L.advance(C,Z)
    if show:
        print('next',V.nrows(),[(str(pp(k)),M.rank())for k,M in E.items()],flush=True)
        for M in (E[fkey(ring().gens()[order[1]])],sum((A*deg(k)[order[1]]for k,A in E.items()),zero(V.nrows()))):
            print('slopes',sp.factor(sp.Matrix(M.tolist()).charpoly().as_expr()))
    return L,E,V
if __name__=='__main__':
    for i in range(3):setup(i,4,show=True)
