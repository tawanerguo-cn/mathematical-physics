"""NLP pentagon triangle 1,2: Laurent shifts of the angular and lambda kernels."""
from v20jric import *
from v20rvjet_lambda import (R0,T,V,Tm,Rm,PT,PR,g0,g1,C0,D0,Cw,vecadd,vec,move,invtri)
from v20jpent_alltwo import two_eik
from v20jric_reduce import Fast,Series
from v20jpent_cross import moments2
from math import factorial,comb
def charts(z,det):
    p,q,f,x,y,r,v,w,d,g=map(int,z)
    assert w==0 and d>=0
    if q<0 and f<0:
        for a,c in ((q+1,f),(q,f+1)):
            for j,t,ex,m in charts((p,a,c,x,y,r,v,w,d,g),det):
                yield j,t-1,ex,m
        return
    j=2-det
    if q<0:
        j=(0,2,1)[j];q,f=f,q;x,y=y,x;v,w=w,v
    assert q>=0 and w>=0
    for i in range(w+1):
        yield j,0,(p,q,f,x+i,y,r+w-i,v,d,g),comb(w,i)
@lru_cache(None)
def angular_n(j,f,g):
    if f>=-2:return ang(j,f,g)
    n=f+1
    a,c=(r*b for r in slope_i(j)[:2])
    if g:
        return qm(plus(mm(angular_n(j,n,1),2),qm(angular_n(j,n+1,1),-1),
                       dmul(qm(angular_n(j,f,0),-1))),i=-2)
    M=angular_n(j,n,0)
    v=plus(mm(M,1+2*b+2*a+2*n+2*c),qm(M,-c),qm(angular_n(j,n+1,0),-1-2*b-a-n-c))
    if c:
        v=plus(v,qm(ix(2),c,j=1),*(qm(angular_n(j,k,0),c,j=2)for k in range(n,0)))
    return qm(v,1/(a+n),i=-2)
@lru_cache(None)
def spherical(j,f,q,g):
    assert q>=0
    return plus(*(qm(angular_n(j,f+k,g),(-1)**k*comb(q,k))for k in range(q+1)))
@lru_cache(None)
def euler(n,A,k):
    """Vector integral of lambda^n (1-t lambda)^(-A) (1-r lambda)^(-k)."""
    if A<0:return vecadd(euler(n,A+1,k),move(euler(n+1,A+1,k),T,-1))
    if k<0:return vecadd(euler(n,A,k+1),move(euler(n+1,A,k+1),R0,-1))
    if k<=2 and A<=1:return rational(n,A,k)
    if A and k:return vecadd(move(euler(n,A,k-1),PT),move(euler(n,A-1,k),PR,-1))
    if n>0:
        axis=T if A else R0
        return move(vecadd(euler(n-1,A,k),move(euler(n-1,max(A-1,0),max(k-1,0)),c=-1)),times(axis,-1))
    if n==-1:
        return vecadd(euler(-1,max(A-1,0),max(k-1,0)),move(euler(0,A,k),T if A else R0))
    assert n==0 and k>1 and A==0
    m=k-1
    W=vecadd(move(g1,times(Rm,-m)),move(g0,c=-1),move(Cw,c=-1),
             *(move(vec(C0,euler(0,0,h)),R0,-b)for h in range(1,k)),
             move(euler(0,1,m),T,b))
    return move(vec(invtri(m+2*b,-2*b,R(m)),W),times(R0,-1))
@lru_cache(None)
def hypernum(l,h,eta):
    """Numerator of 2F1(1+eta,b+l;1+2b+l+h;1-z) in the H(z),1 basis."""
    assert l>=0 and h>=0
    D={(0,0):R(1)}
    for g0_ in range(l):
        u=(1+2*b+g0_)/(b+g0_)
        D={k:u*w for k,w in D.items()}
        for i in range(g0_+1):put(D,(i,1),-u*sign(i)*comb(g0_,i))
    for h0 in range(h):
        j=l+h0
        u=(1+2*b+j)/(1+b+h0)
        D={(k+1,i):-u*w for (k,i),w in D.items()}
        for i in range(j+1):put(D,(i,1),u*sign(i)*comb(j,i))
    for k in range(1,eta+1):
        M={}
        for (e,i),w in D.items():
            put(M,(e,i),w*(k-l-h+e)/k)
            put(M,(e-1,i),-w*e/k)
            if i==0:
                put(M,(e,0),-w*b/k);put(M,(e-1,0),-w*b/k)
                put(M,(e-1,1),w*(2*b)/k)
        D={k:v for k,v in M.items()if v}
    return {k:v for k,v in D.items()if v}
@lru_cache(None)
def cut_one(nu,eta,A,g):
    a,i,j=nu
    if A>=2:return alpha(nu,eta,A,g)
    l=2+i+j-A;h=a-A
    ratio,G=gamma(((A,-1),(1+h,1),(l,1)),((1+h+l,2),))
    if A==1:
        assert not a and not eta
        U=[]
        for (q,e),(w0,w1)in hyper(A,1+i,1+j).items():
            for m in range(j+1):
                n=i+m-e
                if n<0:assert n==-1 and not(2*w0+w1)
                Y=euler(n,A,q)
                U.append(shift(mix(shift(Y[0],c=w0),shift(Y[1],c=w1)),times(R0,-e),sign(m)*comb(j,m)))
        return ratio,G,mix(*U)
    D=hypernum(l,h,eta)
    L=[]
    for (k,z),w in D.items():
        for m in range(j+1):
            n=i+m+k
            if n<0:
                assert n==-1
                assert not (2*D.get((k,0),R())+D.get((k,1),R()))
            Y=euler(n,A,l+h)
            L.append(shift(Y[z],times(R0,k),w*sign(m)*comb(j,m)))
    return ratio,G,mix(*L)
@lru_cache(None)
def cut_two(nu,eta,A,g):
    if A>=1:return two_eik(nu,eta,A)
    n,l,j=nu
    i=2+n+l-A-(1+eta);h=1+j-A
    r,G=gamma(((A,-1),(i,1),(h,1)),((i+h,2),))
    M=mix(*(shift(euler(l+m,A,1+eta)[1],c=sign(m)*comb(n,m))for m in range(n+1)))
    return r,G,M
def triangle(i,nu,eta,A,g):
    return (cut_one if i==1 else cut_two)(nu,eta,A,g)
