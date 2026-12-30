"""Tangent IBP on each projected triangle. All boundary bubbles kept.
Rational coefficient storage: eight monomial factors, numerator in Y,t,b, and
a univariate b denominator. No series truncation is made."""
from v20rfseven_guard import install
if __name__=='__main__':install(865)
from v20backm1rv_colreduce import *
import sympy as sp
from heapq import heappop,heappush
from dataclasses import dataclass,field
from functools import lru_cache
FACS=FACT+(1-(1-Y)*t,1-(1-Y)*(1-t))
D0=P([1]);E0=(0,)*8
@lru_cache(12000)
def mprod(v):
    return prod((f**i for f,i in zip(FACS,v)if i),start=ONE)
@dataclass(slots=True)
class F:
    p:tuple
    w:object
    d:object=field(default_factory=lambda:D0)
    def __bool__(self):return bool(self.w)
    def __mul__(self,b):
        if isinstance(b,F):
            if not self or not b:return o
            return F(plus(self.p,b.p),self.w*b.w,self.d*b.d)
        return F(self.p,self.w*b,self.d)
    __rmul__=__mul__
    def __neg__(self):return F(self.p,-self.w,self.d)
    def __add__(self,b):
        if not self:return b
        if not b:return self
        if self.d!=b.d:
            a=self.d.gcd(b.d);d=self.d//a;h=b.d//a
            w1=self.w*fpoly(h);w2=b.w*fpoly(d);den=self.d*h
        else:w1=self.w;w2=b.w;den=self.d
        if self.p==b.p:return F(self.p,w1+w2,den)
        p=tuple(map(min,self.p,b.p))
        return F(p,w1*mprod(minus(self.p,p))+w2*mprod(minus(b.p,p)),den)
    def simple(self):
        if not self:return o
        p=list(self.p);w=self.w;d=self.d
        for i,f in enumerate(FACS):
            while p[i]<0:
                a,r=divmod(w,f)
                if r:break
                w=a;p[i]+=1
        if d.degree()>0:
            g=w.gcd(fpoly(d))
            if g and g.degrees()[2]:
                w//=g;d//=P([g[(0,0,j)]for j in range(1+int(g.degrees()[2]))])
        return F(tuple(p),w,d)
o=F(E0,ZERO,D0);one=F(E0,ONE,D0)
y,r=sp.symbols('y r')
u=1-y
fs=(u,y,r,1-r,1-y*(1-r),1-y*r,1-u*r,1-u*(1-r))
def spoly(q):
    p=sp.Poly(q,y,r)
    return CTX.from_dict({k+(0,):Q(str(a))for k,a in p.terms()})
@cache
def convert(z):
    if not z:return o
    a,d=map(spoly,sp.fraction(sp.cancel(z)))
    p=[0]*8
    for i,k in enumerate(FACS):
        while not d%k:p[i]-=1;d//=k
        while not a%k:p[i]+=1;a//=k
    assert d.is_constant(),(z,d)
    return F(tuple(p),a/next(d.terms())[1],D0)
def mass(m):
    if m.bit_count()<2:return sp.S.Zero
    return prod(k**i for k,i in zip(fs,S[m]))
def adj(tab,k,v):
    if not v:return
    if k in tab:v=v+tab[k]
    if v:tab[k]=v
    else:tab.pop(k,None)
@cache
def gm(G):
    # U=x*z, x=beta_i, z=m_j beta_j+m_k beta_k.
    a,b,c=[mass(G[i]^G[j])for i,j in ((0,1),(1,2),(0,2))]
    assert c and not(a and b)
    i,j,k,m,n=(2,1,0,b,c)if b else(0,1,2,a,c)
    def vec(x,y,z):
        out=[0]*3
        out[i]=x;out[j]=y;out[k]=z
        return sp.Matrix(out)
    X=vec(1,0,0);Z=vec(0,m,n)
    S=X*Z.T+Z*X.T
    d=n-m
    base=vec(0,n/d,-m/d)
    def cv(t):return tuple(convert(w)for w in t)
    W=cv(base)
    if not G[0]&1:return W,None
    P=sp.Matrix([mass(m)for m in G])
    v=sp.Matrix([P[1]-P[2],P[2]-P[0],P[0]-P[1]])
    L=S*v
    p=sp.cancel(P.dot(base))
    if not p:return W,None
    Q=convert(1/p)
    M=sp.ones(3,1).row_join(P).row_join(L)
    if not sp.cancel(M.det()):
        z=next(sp.cancel(L[h]/(P[h]-p))for h in range(3)if sp.cancel(P[h]-p))
        assert z and all(not sp.cancel(x)for x in L-z*(P-sp.ones(3,1)*p))
        return W,(Q,cv(-v/(p*z)),None)
    # beta_i = d_i + h_i P + k_i v.grad U on the simplex.
    coeff=M.inv().T
    zero=coeff[:,0]
    tau=sp.cancel(zero.dot(S*zero))
    assert tau
    return W,(Q,cv(v),([cv(coeff[l,:])for l in range(3)],cv(zero),convert(tau),convert(1/tau)))
def marked(G):return bool(G[0]&1)
def desc(G,T,push,c,J,v,l,w,coef):
    for i,k in enumerate(coef):
        if not k:continue
        a=w*k
        if v[i]:push(c,J,shift(v,i,-1),l,a*v[i])
        else:
            g=cut(G,i)
            if (g[0]^g[1]).bit_count()<2:continue
            if not l:g=cumulative(g)
            adj(T,(g,c,J,cut(v,i),l),a)
def scalar(G,T,c,J,w,push,W,Q,tau,itau):
    z=(0,0,0)
    while J!=1:
        if J>1:
            a=w*itau;k=J-1
            push(c,J,z,0,w*Q)
            w=a*(2*J-3-2*B)
        else:
            a=w*F(E0,ONE,P([1-2*J,2]));k=J
            push(c,J+1,z,0,a*tau*Q)
            w=-(a*tau)
        desc(G,T,push,c,k,z,1,a,W)
        J+=1 if J<1 else -1
    return w
def eliminate(G,D,T,I):
    W,data=gm(G)
    K=[];seen=set();X={}
    def push(c,J,v,l,w):
        if not w:return
        key=(-l,-sum(v),c,J,v)
        if key not in seen:heappush(K,key);seen.add(key)
        adj(X,key,w)
    for k,w in D.items():push(*k,w)
    D.clear()
    while K:
        key=heappop(K);w=X.pop(key,None)
        if not w:continue
        l,n,c,J,v=key;l=-l;n=-n
        if not l or data is None:
            q=w*F(E0,ONE,P([2+n-2*J-l,2]))
            desc(G,T,push,c,J,v,l,q,W)
            continue
        Q,V,A=data
        if l>1:
            q=w*Q*QF(l-1)
            desc(G,T,push,c,J,v,l-1,q,W)
            push(c,J,v,l-1,q*(2*J+l-3-n-2*B))
        elif A is None:
            push(c,J,v,0,w*Q)
            desc(G,T,push,c,J-1,v,1,w,V)
        elif n:
            i=v.index(max(v));z=shift(v,i,-1)
            h,p,k=A[0][i]
            push(c,J,z,1,w*h)
            push(c,J,z,0,w*p)
            desc(G,T,push,c,J-1,z,1,w*k,V)
        else:adj(I,(G,c),scalar(G,T,c,J,w,push,A[1],Q,A[2],A[3]))
    assert not X
def QF(k):return Q(1,k)
