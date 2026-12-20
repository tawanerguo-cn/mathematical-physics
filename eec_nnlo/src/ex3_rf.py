"""Exact rational functions for the X integral, Q[p,q,l,w], l=rho."""
from flint import fmpq_mpoly_ctx,fmpq
from collections import defaultdict
from functools import lru_cache
import math
ctx=fmpq_mpoly_ctx.get(['p','q','l','w'])
vars=ctx.gens();zero=ctx.constant(0);one=ctx.constant(1)
def poly(a):return a if isinstance(a,type(one)) else ctx.constant(a)
def rat(a):return a if isinstance(a,F) else F(a)
def serial(a):return [[list(map(int,k)),int(v.p),int(v.q)] for k,v in a.terms()]
def unserial(s):return ctx.from_dict({tuple(k):fmpq(h,j) for k,h,j in s})
class F:
    def __init__(self,n=0,d=1):
        n=poly(n);d=poly(d)
        if not d:raise ZeroDivisionError(n)
        if not n:self.n=zero;self.d=one;return
        if not d.is_constant():
            g=n.gcd(d)
            if not g.is_one():
                n=n//g;d=d//g
        b=d.leading_coefficient()
        if b!=1:n=n*(1/b);d=d*(1/b)
        self.n=n;self.d=d
    def __add__(self,b):
        if not b:return self
        b=rat(b)
        if not self:return b
        if self.d==b.d:return F(self.n+b.n,self.d)
        return F(self.n*b.d+b.n*self.d,self.d*b.d)
    __radd__=__add__
    def __neg__(self):
        x=F();x.n=-self.n;x.d=self.d;return x
    def __sub__(self,b):return self+(-b)
    def __rsub__(self,b):return b+(-self) if isinstance(b,F) else (-self)+b
    def __mul__(self,b):
        if not b or not self:return F()
        b=rat(b)
        return F(self.n*b.n,self.d*b.d)
    __rmul__=__mul__
    def __pow__(self,k):return F(self.n**k,self.d**k) if k>=0 else F(self.d**(-k),self.n**(-k))
    def __truediv__(self,b):
        b=rat(b)
        return F(self.n*b.d,self.d*b.n)
    def __rtruediv__(self,b):return rat(b)/self
    def __bool__(self):return bool(self.n)
    def __eq__(self,b):return self.n==rat(b).n and self.d==rat(b).d
    def __hash__(self):return hash((str(self.n),str(self.d)))
    def __repr__(self):return str(self.n) if self.d.is_one() else '('+str(self.n)+')/('+str(self.d)+')'
    def diff(self,i):return F(self.n.derivative(i)*self.d-self.d.derivative(i)*self.n,self.d**2)
    def at(self,i,v):return F(self.n.subs({i:v}),self.d.subs({i:v}))
    def val(self,*a):return self.n(*a)/self.d(*a)
    def dump(self):return [serial(self.n),serial(self.d)]
    @classmethod
    def load(cls,data):return cls(*map(unserial,data))
p,q,l,w=map(F,vars)

def factors(f):
    f=rat(f)
    assert f
    r=defaultdict(int)
    for pol,s in [(f.n,1),(f.d,-1)]:
        c,g=pol.factor()
        assert abs(c)==1,(f,c)
        for piece,n in g:r[F(piece)]+=n*s
    return dict(r)
def coeffs(f,i):
    if not f:return []
    cs=[zero]*(f.degrees()[i]+1)
    for j in range(len(cs)):
        cs[j]=f.subs({i:0})
        if j+1<len(cs):f=(f-cs[j])//vars[i]
    return cs
def local_coeff(pol,i,b,n):
    # expansion at t=b, or t=infty if b is None.
    arr=coeffs(pol,i)
    if b is None:
        return [F(c) for c in (arr[::-1]+[zero]*n)[:n]]
    if not b:return [F(c) for c in (arr+[zero]*n)[:n]]
    m=len(arr)-1
    return [F(sum((a*math.comb(j,k)*b.n**(j-k)*b.d**(m-j) for j,a in enumerate(arr) if j>=k),zero),b.d**(m-k)) if k<=m else F() for k in range(n)]

def partial(f,i):
    # exact partial fractions in t at linear finite factors and infinity.
    if not f:return {}
    t=vars[i];d=f.d;out={}
    poles=[]
    for factor,n in d.factor()[1]:
        if not factor.degrees()[i]:continue
        assert factor.degrees()[i]==1,(i,factor)
        lead=factor.derivative(i)
        b=F(-factor.subs({i:0}),lead)
        poles.append((b,n,(d//(factor**n))*(lead**n)))
    n=f.n.degrees()[i]-f.d.degrees()[i]+1
    if n>0:poles.append((None,n,f.d))
    for b,n,d in poles:
        A=local_coeff(f.n,i,b,n); B=local_coeff(d,i,b,n)
        for j in range(n):
            A[j]=(A[j]-sum((A[k]*B[j-k] for k in range(j)),F()))/B[0]
            if A[j]:out[b,(n-j-1 if b is None else j-n)]=A[j]
    return out
def pdump(dic):
    return [[k,v.dump()] for k,v in dic.items() if v]
def pload(data):return {tuple(k):F.load(v) for k,v in data}
def lead(f,i,e):
    # local signed leading coefficient at 0 or 1 in inside distance
    def lt(poly):
        n=0
        while True:
            a=poly.subs({i:e})
            if a:return a*(-1 if e else 1)**n
            n+=1;poly=poly.derivative(i)*(fmpq(1,n))
    return F(lt(f.n),lt(f.d))
