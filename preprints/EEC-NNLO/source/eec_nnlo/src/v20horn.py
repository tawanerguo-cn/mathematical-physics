"""Absolute beta/Horn sum for each monomial in v20. No quadrature or pole fits."""
from dataclasses import dataclass
from collections import defaultdict,Counter
from functools import lru_cache
from itertools import product
from math import factorial,prod,comb,ceil
import numpy as np
from flint import (fmpq as Q, fmpq_poly as Poly, fmpz_mat, arb, arb_series, ctx,
                   fmpq_series, fmpq_mpoly_ctx)
from v20kernel import family,Family,fall
from fractions import Fraction
def rational(z):
    t=Fraction(str(z))
    if not 0<t<1:raise ValueError('require 0 < z < 1')
    return Q(t.numerator,t.denominator)
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def unit_atoms(P):
    """1-P/P(1)=sum_{i,r} h_{i,r} t^r(1-t_i), h>=0."""
    M=sum(P.values());h=defaultdict(Q)
    for a,w in P.items():
        assert w>0
        r=[0]*len(a)
        for i,k in enumerate(a):
            for _ in range(k):
                h[i,tuple(r)]+=w/M
                r[i]+=1
    return dict(h)
def coeffs(poly,V,z):
    v={}
    for m,c in poly.terms():
        a=tuple(map(int,m[:-1]))
        v[a]=v.get(a,Q(0))+c*z**int(m[-1])
    v={a:w for a,w in v.items()if w}
    assert v and min(v.values())>0
    A=np.array(list(v),dtype=np.int64)@V.T
    m=np.min(A,axis=0)
    return tuple(map(int,m)),{tuple(map(int,a)):c for a,c in zip(A-m,v.values())}
@dataclass
class Block:
    cut:str
    color:int
    z:Q
    a:tuple
    slope:tuple
    power:tuple
    rate:tuple
    P:list
    numer:list
    factor:Poly
    @property
    def poles(self):return sum(t<=0 for t in self.a)
    @property
    def dim(self):return len(self.a)
    @property
    def mass(self):return tuple(sum(q.values()) for q in self.P)
    @property
    def rho(self):
        return max((1-p[(0,)*self.dim]/m for p,m in zip(self.P,self.mass)),default=Q(0))
    def exponents(self):
        for r in product(*(p.items() for p in self.numer)):
            yield tuple(map(sum,zip(*(a for a,w in r)))) if r else (0,)*self.dim,prod(w for a,w in r)
    def check(self):
        if not all(x>0 or s!=0 for x,s in zip(self.a,self.slope)):
            raise ArithmeticError('identically logarithmic axis, check routing')
        if not all((0,)*self.dim in p and min(p.values())>0 for p in self.P):
            raise ArithmeticError('no positive constant after cone transformation')
        assert len(self.a)==len(self.slope) and len(self.P)==len(self.power)==len(self.rate)
        return self
    def at(self,t,b,mp):
        def ev(p):
            return mp.fsum(mp.mpf(str(w))*prod(x**k for x,k in zip(t,r))for r,w in p.items())
        f=mp.fsum(mp.mpf(str(x))*b**j for j,x in enumerate(self.factor.coeffs()))
        f*=prod(x**(q+b*s) for x,q,s in zip(t,self.a,self.slope))
        return f*prod(ev(p)for p in self.numer)/prod(ev(p)**(q+b*s)for p,q,s in zip(self.P,self.power,self.rate))
class Cone:
    def __init__(self,f,V,z):
        self.f=f;self.V=V;self.z=rational(z)
        self.det=int(abs(fmpz_mat(V.tolist()).det()))
        if self.det==0:raise ValueError('singular cone')
        parts=[coeffs(p,V,self.z) for p in f.P]
        self.B=np.array([u for u,p in parts]).T
        self.P=[p for u,p in parts]
        self.slope=tuple(map(int,V@f.slope-self.B@f.rate))
        self.cache={}
    def jet(self,k):
        if k not in self.cache:
            self.cache[k]=coeffs(self.f.s[k[0]][k[1]],self.V,self.z)
        return self.cache[k]
    def block(self,row):
        c,j,i,l,w,u,v,F=row
        rs=self.V@u-self.B@v
        numer=[]
        for k in F:
            t,p=self.jet(k)
            rs+=t
            numer.append(p)
        fac=Poly([0]*j+[w*self.det])*fall(Poly([2,1]),i)*fall(Poly([-3,-2]),l)
        return Block(self.f.cut,c,self.z,tuple(map(int,rs)),self.slope,v,self.f.rate,self.P,numer,fac).check()
def iterblocks(kind,idx,z,col=None,cone_ids=None,term_ids=None):
    f=family(kind,idx)
    V=f.basis();A=f.cones(V)
    if cone_ids is None:cone_ids=range(len(A))
    for j in cone_ids:
        s=Cone(f,V[A[j]],z)
        for k,row in enumerate(f.expanded(col)):
            if term_ids is None or k in term_ids:yield j,k,s.block(row)
def majorant(B,r=None):
    """Arb factors (C,H,A,r,rho) in the proof. C includes normalization."""
    if r is None:r=Q(1,2*max(4,*map(abs,B.slope)))
    assert 0<r<=Q(1,2*max(4,*map(abs,B.slope)))
    R=arb(r)
    k=2 if B.cut=='UV' else 3
    J=k+1
    def lg(a):
        return 2*(a*R)**2/(1-a*R)
    C=(lg(1)+lg(2)+lg(J)).exp()
    C*=2*(1+2*R)/((1-J*R)*(2-J*R))
    C*=(arb.pi()*R).exp() if B.cut=='RV' else arb('0.5')
    C*=arb(B.z*(1-B.z))**(-R)
    C*=sum(abs(arb(w))*R**i for i,w in enumerate(B.factor.coeffs()))
    C*=prod(arb(sum(p.values())) for p in B.numer)
    C*=2**B.dim
    for M,a,s in zip(B.mass,B.power,B.rate):
        C*=arb(M)**(-a)*(abs(arb(M).log())*abs(s)*R).exp()
    H=sum(ceil(Fraction(str(abs(a)+abs(s)*r))) for a,s in zip(B.power,B.rate))
    A=sum(max(0,1-v) for v in B.a)
    return C,H,A,r,B.rho
def tail(B,N,j=0):
    """Bound [b^j] in all layers of degree strictly greater than N."""
    C,H,A,r,rho=majorant(B)
    if not rho:return arb(0)
    if j < -B.poles:return arb(0)
    n=N+1
    q=rho*Q(n+H,n+1)*((r+n+2)/(r+n+1))**A
    if q>=1:return arb('+inf')
    return C*arb(r)**(-j)*comb(n+H-1,n)*(1+arb(n+1)/arb(r))**A*arb(rho)**n/arb(1-q)
def atoms(B,positive=True):
    """Positive (r,m) factors or their compact signed contraction."""
    z=(0,)*B.dim
    for j,(p,M) in enumerate(zip(B.P,B.mass)):
        if len(p)==1: continue
        if positive:
            v={(r,tuple(int(i==k)for k in range(B.dim))):q for (i,r),q in unit_atoms(p).items()}
        else:
            v={(r,z):(int(r==z)-q/M) for r,q in p.items()}
        yield j,v
def multiply(A,B):
    out=defaultdict(Q)
    for (r,m),c in A.items():
        for (s,n),w in B.items():
            out[add(r,s),add(m,n)]+=w*c
    return {k:v for k,v in out.items()if v}
def total_multi(K,d):
    """Weak compositions of each total up to K."""
    if d==0:
        yield ();return
    for k in range(K+1):
        for a in total_multi(K-k,d-1):yield (k,)+a
def rational_part(B,N,top=0,positive=True):
    """Exact rational jet of b^poles times the finite sum before its scale.
    Positive atoms give the defining sum. With positive=False first close
    (1-t_i) by an exact integer difference, never by floating subtraction.
    """
    p=B.poles;cap=p+top+1
    assert 1<=cap<=ctx.cap and N>=0
    null=(0,)*B.dim
    one=fmpq_series([1],prec=cap)
    b=fmpq_series([0,1],prec=cap)
    @lru_cache(None)
    def beta(i,u,n):
        a=B.a[i]+u;s=B.slope[i]
        k=int(B.a[i]<=0)
        d=one
        for r in range(n+1):
            if a+r:d*=a+r+s*b
            else:
                assert s!=0 and k
                d*=s;k-=1
        return factorial(n)*(b if k else one)/d
    @lru_cache(None)
    def integrate(r,m):return prod(beta(i,u,n)for i,(u,n)in enumerate(zip(r,m)))
    bases=[];weights=[];parts=[]
    for j,A in atoms(B,positive):
        powers=[{(null,null):Q(1)}];w=[one]
        for i in range(N):
            powers.append(multiply(powers[-1],A))
            w.append(w[-1]*(B.power[j]+i+b*B.rate[j])/(i+1))
        parts.append(powers);weights.append(w)
    result=fmpq_series([],prec=cap)
    nums=defaultdict(Q)
    for r,u in B.exponents():nums[r,null]+=u
    for multi in total_multi(N,len(parts)):
        L=nums
        for i,k in enumerate(multi):
            if k:L=multiply(L,parts[i][k])
        coef=prod(weights[i][k]for i,k in enumerate(multi))
        result+=coef*sum((w*integrate(r,m) for (r,m),w in L.items()),fmpq_series([],prec=cap))
    return result*fmpq_series(B.factor.coeffs(),prec=cap)*prod(M**(-q)for M,q in zip(B.mass,B.power))
def scale(B,cap):
    """Taylor jet of the remaining transcendental prefactor."""
    b=arb_series([0,1],prec=cap)
    k=2 if B.cut=='UV' else 3
    x=(arb(B.z*(1-B.z)).log()-k*arb.const_euler()-
       sum(s*arb(m).log() for m,s in zip(B.mass,B.rate)))
    L=x*b+(3+2*b).lgamma()-(1+b).lgamma()-(3+(k+1)*b).lgamma()
    return L.exp()/(1+b)*((arb.pi()*b).cos() if B.cut=='RV' else arb('0.5'))
def truncated(B,N,top=0,positive=False):
    cap=B.poles+top+1
    jet=rational_part(B,N,top,positive)
    res=arb_series([arb(c)for c in jet.coeffs()],prec=cap)*scale(B,cap)
    return {i-B.poles:res[i]for i in range(cap)}
def enclose(B,N,top=0):
    return {k:c+arb(0,tail(B,N,k))for k,c in truncated(B,N,top).items()}
