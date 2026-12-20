"""Bare q -> 4 transverse graphs with up to two 3-body and at least one 4-body
propagator. Joint x and angular-Schwinger logarithmic connection.
"""
from v20connection import *
from flint import fmpq_poly as Poly
from math import prod,factorial

@lru_cache(None)
def cases(col=3):
    ans=defaultdict(list)
    for idx,(I,J,P) in enumerate(series()):
        if 15 not in I:continue
        for c,j,X,D,a,v in P:
            if c!=col:continue
            p=tuple(i for i,t in enumerate(D)if t<0)
            ans[tuple(I),p,tuple(J)].append((j,tuple(X),tuple(D),Q(a,v),idx))
    return ans

def denum(x):
    """Exponents (x,y,r,s,u,v,t,a,d,c,e,w)."""
    return tuple(map(int,x))

@lru_cache(None)
def DF(I):
    U,F,M=make(I,range(5))
    return U,F

@lru_cache(None)
def deriv(I,p,indices):
    U,F=DF(I)
    g=ring().gens()
    for j in indices:
        U=U.derivative(7+j)
        F=F.derivative(7+j)
    zero={str(g[i+7]):0 for i in range(5)if i not in p}
    return U.subs(zero),F.subs(zero)

def partition(lst):
    if not lst:yield ();return
    k=lst[0]
    for u in partition(lst[1:]):
        yield ((k,),)+u
        for j,m in enumerate(u):
            yield u[:j]+((k,)+m,)+u[j+1:]

def fall(P,k):
    out=Poly([1])
    for i in range(k):out*=P-i
    return out

@lru_cache(None)
def tensors(I,p,D):
    T=tuple(i for i,m in enumerate(D)for k in range(m))
    A=len(I)-sum(D)
    V=defaultdict(lambda:ring().constant(0))
    for blocks in partition(T):
        for kinds in product((0,1),repeat=len(blocks)):
            m=sum(kinds);n=len(kinds)-m
            H=prod((deriv(I,p,t)[i] for i,t in zip(kinds,blocks)),start=ring().constant(1))
            if H:V[n,m]+=H
    for k in p:assert D[k]<0
    return [(A-3-n,2-A-m,R,
             fall(Poly([A-3,-3]),n)*fall(Poly([2-A,2]),m)*((-1)**len(T)))
        for (n,m),R in V.items()]

def gamma(A):
    """b*Gamma(A-2-2b)/Gamma(1-2b) times (1+2b) for A>=1."""
    assert A>=1
    b=Poly([0,1])
    if A==1:return Poly([Q(1,2)])
    if A==2:return -(1+2*b)/2
    return b*(1+2*b)*prod(n-2*b for n in range(1,A-2))

def summands(I,p,J,order,col=3,scale=False):
    """Rational powers before integrating the W form. Includes b*(1+2b)."""
    assert 15 in I and I.count(15)<=2
    gauge,=set(range(4))-set(order)
    numer=defaultdict(Poly)
    if scale:
        mask,=set(I)-{15}
        outside,=[i for i in range(4)if not mask>>i&1]
    for j,X,D,z,idx in cases(col)[I,p,J]:
        A=len(I)-sum(D)
        ex=list(X)+[0]*8
        for j0,m in enumerate(sorted(set(I)-{15})):
            ex[4+j0]=I.count(m)-1
            z/=factorial(I.count(m)-1)
        for i,k in enumerate(D):
            l,r=ang[i];ex[l]-=k;ex[r]-=k
            if k<0:
                ex[7+i]=-k-1
                z/=factorial(-k-1)
        ex[0]+=4-A;ex[1]+=4-A
        c=Poly([0]*j+[z])*gamma(A)
        for f,l,R,w in tensors((15,)*len(I)if scale else I,p,D):
            row=w*c
            for m,r in R.terms():
                e=[int(x)+int(y)for x,y in zip(ex,m)]
                e[gauge]=0
                key=tuple(e),f,l
                if scale:key+=(4+X[outside]-len(I)-(mask&3).bit_count(),)
                numer[key]+=row*r
    return {k:v for k,v in numer.items()if v}
def powers(I,p,J,scale=False):
    g=ring().gens()
    U,F,_=make((15,)if scale else I,p)
    v=[fkey(t)for t in g]
    if scale:
        mask,=set(I)-{15}
        outside,=[i for i in range(4)if not mask>>i&1]
    def S(m):
        H=sum(g[i]for i in range(4)if m>>i&1)
        if scale and m>>outside&1:H+=g[4]*g[outside]
        return H
    W=[(S(15),-5)]
    for m in J:W.append((S(m),-1))
    return U,F,W,v

def scaled(I,p,J):
    g=ring().gens()
    U,F,W,v=powers(I,p,J,True)
    H={}
    for a,e in [(U,-3),(F,2),(W[0][0],-8),(1+g[4],2),*zip(g[:4],(4,4,1,1))]:
        expand(H,a,identity(1),e)
    for k,e in W[1:]:expand(H,k,sparse(1))
    for i in [4,*[j+7 for j in p]]:expand(H,g[i],sparse(1))
    return clean(H)
