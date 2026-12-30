"""Rational contiguity and IBP in lambda for the two-mass eikonal."""
from v20rvjet_ibp import *
from math import comb
O=(0,0,0,0,0)
T=(1,0,0,0,0);R0=(1,0,0,1,-1)
Tm=(0,1,0,0,0);Rm=(0,1,0,0,-1)
U=(0,0,1,0,0);V=(0,0,0,1,0)
PT=(0,-1,-1,0,1);PR=(0,-1,-1,1,0)
def base(i):return {(O,i):R(1)}
def mix(*xs):
    out={}
    for row in xs:
        for k,v in row.items():put(out,k,v)
    return {k:v for k,v in out.items() if v}
def shift(row,dt=O,c=1):
    return {(add(m,dt),i):q*c for (m,i),q in row.items()if c and q}
def vec(A,X):
    return [mix(*(shift(y,c=a)for a,y in zip(row,X)if a))for row in A]
def vecadd(*xs):return [mix(*r)for r in zip(*xs)]
def move(X,dt=O,c=1):return [shift(w,dt,c)for w in X]
C0=[[1,-2],[0,0]];D0=[[-2,2],[0,0]];I=[[1,0],[0,1]]
g0=[shift(base(0),c=2),base(0)];g1=[base(2),base(1)]
L=[base(3),mix(base(1),shift(base(0),c=-1))]
Y=[base(4),base(5)]
Cw=vecadd(g1,move(g0,c=-1),move(L,c=-1),move(vec(D0,Y),c=-1))
def invtri(a,b,c):return [[1/a,-b/(a*c)],[0,1/c]]
@lru_cache(None)
def polyn(n):
    # Integral lambda^n g
    W=g1
    for V0,M,Z in [(T,I,L),(R0,D0,Y)]:
        W=vecadd(W,move(vec(M,Z),times(V0,-n-1),-1))
        for j in range(1,n+1):
            W=vecadd(W,move(vec(M,polyn(n-j)),times(V0,-j),-b))
    # I+C+D=diag(0,1)
    return [shift(W[0],c=R(1)/(n+1)),shift(W[1],c=1/(n+1+b))]

@lru_cache(None)
def rational(n,A,k):
    # lambda^n (1-t lambda)^(-A) (1-r lambda)^(-k)
    if A and k:
        return vecadd(move(rational(n,A,k-1),PT),move(rational(n,A-1,k),PR,-1))
    if not (A or k):
        assert n>=-1
        if n==-1:
            # Component H corresponds to H-2, the constant cannot have a pole.
            return [shift(Cw[0],c=1/b),{}]
        return polyn(n)
    X=T if A else R0
    j=k+A
    if n>0:
        return move(vecadd(rational(n-1,A,k),move(rational(n-1,max(0,A-1),max(0,k-1)),c=-1)),times(X,-1))
    if n==-1:
        return vecadd(rational(-1,max(0,A-1),max(0,k-1)),move(rational(0,A,k),X))
    if j==1:return move(L if A else Y,times(X,-1),-1/b)
    assert j==2 and not A
    W=vecadd(move(g1,times(Rm,-1)),move(g0,c=-1),move(Cw,c=-1),
             move(vec(C0,rational(0,0,1)),R0,-b),move(rational(0,1,1),T,b))
    return move(vec(invtri(1+2*b,-2*b,R(1)),W),times(R0,-1))

@lru_cache(None)
def hyper(A,l,m):
    # H(c=2b+n,d=A-b) as a sum of (1-z)^(-k) z^(-e) times H0,1.
    if A==1:res={(0,1):(R(-1),R(2))}
    else:res={(0,0):(R(1),R(0))}
    for j in range(l+m-2*A):
        c=2*b+j
        q=(c+1)/(c+A-b)
        res={(k+1,e):(a*q,d*q)for (k,e),(a,d)in res.items()}
        u,v=res.get((1,0),(R(),R()))
        res[1,0]=u,v-q
    return res
@lru_cache(None)
def lam(A,l,m):
    ans={}
    for (k,e),(a,d)in hyper(A,l,m).items():
        for i in range(m):
            n=l+i-e-1
            J=rational(n,A,k)
            if n==-1:
                assert not (2*a+d)
            M=mix(shift(J[0],c=a),shift(J[1],c=d))
            ans=mix(ans,shift(M,times(R0,-e),sign(i)*comb(m-1,i)))
    return ans
@lru_cache(None)
def lam_scalar(A,l,m):
    # No H. Integral over x^(l-1)(1-x)^(m-1) (1-tx)^(b-A).
    out={}
    for i in range(m):
        n=l-1+i
        for r in range(n+1):
            c=sign(i+r)*comb(m-1,i)*comb(n,r)/(1+r-A+b)
            put(out,(times(T,-n-1),0),c)
            put(out,(add(times(T,-n-1),times(Tm,1+r-A)),1),-c)
    return out
@lru_cache(None)
def cont(i,j):
    # F(-3b-i,+3b-j;1+b;u) from [F0,theta F0/b]
    F=base(0);Z=shift(base(1),c=b)
    a=-3*b;p=3*b
    for n in [i,j]:
        for k in range(n):
            V=mix(F,shift(mix(Z,shift(Z,U,-1),shift(F,U,-p)),c=1/(1+b-a)))
            Z=shift(mix(F,shift(V,c=-1)),c=a-1)
            F=V;a-=1
        a,p=p,a
    return F

