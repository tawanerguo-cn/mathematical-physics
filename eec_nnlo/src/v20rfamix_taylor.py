"""Coefficient kernels at the common angular face, through any finite Taylor degree.

The W kernel assumes bound = X2-d02-d12+1 >= 0 for contributing rows.
A negative bound can produce a real 1/rho pole; those rows require a
separate regulator expansion, as done by the two lower-topology solvers.
"""
from collections import defaultdict
from functools import lru_cache
from math import comb,factorial
from v20rfamix_ang import one,zero0,b,rf,Q,clean

def add(a,c):return tuple(i+j for i,j in zip(a,c))
def shift(a,k):return tuple(i*k for i in a)
def sub(a,c):return tuple(i-j for i,j in zip(a,c))
def multiply(A,B,n):
    R=[defaultdict(zero0)for _ in range(n+1)]
    for i,T in enumerate(A):
        for j,U in enumerate(B[:n+1-i]):
            if not U:continue
            W=R[i+j]
            for x,v in T.items():
                for y,w in U.items():W[add(x,y)]+=v*w
    return list(map(clean,R))
def power_clean(A,g,n,unit):
    R=[{unit:one}]
    for i in range(1,n+1):
        V=defaultdict(zero0)
        for j,M in A.items():
            if j>i:continue
            w=(one*((g+1)*j-i))/i
            if not w:continue
            for x,v in R[i-j].items():
                for y,z in M.items():V[add(x,y)]+=v*z*w
        R.append(clean(V))
    return R

@lru_cache(None)
def moment(i,j):
    if (i+j)%2:return {}
    q=(i+j)//2
    c=Q(factorial(i)*factorial(j),4**q*factorial(q))/rf(1+b,q)
    return {k:c*comb(q,k)*comb(q,i-k)for k in range(max(0,i-q),min(q,i)+1)}

def axes(n):
    return tuple(tuple(int(j==k)for k in range(n))for j in range(n))

@lru_cache(None)
def kernel_W(n,d12,d13,k,J7,J13,ell):
    # Monomial order D,P,A0,Y,S,1+Y,1+S,1+Y+S,a_2,a_3.
    D,P,A,Y,S,C,J,Sigma,a,c=axes(10)
    unit=(0,)*10
    den=add(S,add(C,P))
    T=[({1:{sub(a,D):-2},2:{shift(D,-1):1}},d12),
       ({1:{sub(c,P):-2},2:{shift(P,-1):1}},d13),
       ({1:{sub(add(Y,a),A):-2},2:{sub(Y,A):1}},-1),
       ({2:{sub(D,add(S,P)):1}},-1),
       ({1:{sub(add(add(Y,S),c),den):-2},2:{sub(A,den):1,sub(add(Y,S),den):1},
         3:{sub(add(Y,a),den):-2},4:{sub(Y,den):1}},-k),
       ({2:{shift(C,-1):1}},-J7),({2:{shift(J,-1):1}},-J13),
       ({2:{shift(Sigma,-1):1}},-5-ell-8*b)]
    W=[{unit:one}]
    for M,g in T:
        if g:W=multiply(W,power_clean(M,g,2*n,unit),2*n)
    out=defaultdict(zero0)
    for m,v in W[2*n].items():
        i,j=m[-2:]
        for r,w in moment(i,j).items():
            key=add(m,add(shift(D,r),shift(P,(i+j)//2-r)))
            out[key[:8]]+=v*w
    return clean(out)

def arbitrary_W(k,J7,J13,l,X,d):
    assert d[-1]==-1
    n=sum(d)-X[2]-k-1
    if n<0:return
    a=(d[0]+d[2],d[1]+d[3]-k-1,-1,X[1]+2,X[3]-k,-k-J7,-J13,-5-l)
    if a[1]<n:raise ValueError('The joint w bubble needs its full rho dependence')
    for m,v in kernel_W(n,d[2],d[3],k,J7,J13,l).items():
        t=add(a,m)
        assert t[1]>=0
        yield t,v

@lru_cache(None)
def kernel_log(n,swap,g,dA,dU,dN,dL):
    # X,P,y,h,M. Output states 1 and 0 encode b log(X/h) and 1.
    X,P,y,h,M=axes(5)
    unit=(0,)*5
    Z=add(P,y)
    gamma=shift(Z,swap)
    p=add(sub(X,M),shift(Z,1-2*swap))
    w0=shift(h,-1)
    common=[({1:{unit:1}},dA),({1:{w0:1}},dU-2*b),
            ({1:{unit:1,sub(X,M):1}},dL+2*b)]
    W=[{unit:one}]
    for D,d in common:W=multiply(W,power_clean(D,d,n,unit),n)
    out=defaultdict(zero0)
    for j in range((n+1)if g else 1):
        coeff=2*b*rf(1+3*b,j-1)/rf(1+b,j)if j else one
        F=power_clean({1:{unit:1,sub(X,gamma):1}},dN-j,n-j,unit)
        V=multiply(W[:n-j+1],F,n-j)
        for l in range(n-j+1):
            fac=coeff*(((-1)**l)*b/l if l else one)
            for k,v in V[n-j-l].items():
                key=add(k,add(shift(p,j),shift(w0,l)))
                out[int(not l),key]+=v*fac
    return clean(out)
def arbitrary_log(case,g,u):
    assert case in (1,3)
    n=1+sum(u[i]for i in (3,4,10,16,17))
    if n<0:return
    swap=case//2
    t=list(u)
    t[1]+=swap*u[16];t[2]+=swap*u[16]
    t[8]+=u[10];t[18]+=u[17]
    for i in (3,4,10,16,17):t[i]=0
    for (h,k),v in kernel_log(n,swap,g,u[4],u[10],u[16],u[17]).items():
        z=t.copy()
        for i,j in zip((0,1,2,8,18),k):z[i]+=j
        yield (h,tuple(z)),v
