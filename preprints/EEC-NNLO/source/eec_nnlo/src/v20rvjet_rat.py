"""Rational b dependence and the regular factors Gamma(1+s b) without Euler's constant."""
import sympy as s
from flint import fmpq as Q,fmpq_poly as P,fmpq_mat as Mat,fmpq_series as Series,ctx
from functools import lru_cache
from collections import defaultdict
from math import prod
B=s.Symbol('b')
N=6
one=P([1])
ctx.cap=max(ctx.cap,24)
def poly(x):
    if isinstance(x,P):return x
    return P([Q(str(x))])if isinstance(x,s.Basic)else P([x])
class R:
    __slots__=('u','v')
    def __init__(self,u=0,v=1):
        if isinstance(u,R):self.u=u.u;self.v=u.v;return
        u,v=poly(u),poly(v)
        if not v:raise ZeroDivisionError()
        if not u:v=one
        if v.degree()>0 and u.degree()>0:
            g=u.gcd(v)
            if g.degree()>0:u=u//g;v=v//g
        if v[0]and v[0]!=1:u=u/v[0];v=v/v[0]
        self.u=u;self.v=v
    def __bool__(self):return bool(self.u)
    def __repr__(self):return f'({self.u})/({self.v})'
    def __add__(self,x):
        if not x:return self
        if not self:return x if isinstance(x,R)else R(x)
        if not isinstance(x,R):x=R(x)
        if self.v==x.v:return R(self.u+x.u,self.v)
        return R(self.u*x.v+self.v*x.u,self.v*x.v)
    __radd__=__add__
    def __neg__(self):return R(-self.u,self.v)
    def __sub__(self,x):return self+(-x)
    def __rsub__(self,x):return -self+x
    def __mul__(self,x):
        if not x or not self:return R()
        if isinstance(x,R):return R(self.u*x.u,self.v*x.v)
        return R(self.u*poly(x),self.v)
    __rmul__=__mul__
    def __truediv__(self,x):
        if isinstance(x,R):return R(self.u*x.v,self.v*x.u)
        return R(self.u,self.v*poly(x))
    def __rtruediv__(self,x):return R(x)*R(self.v,self.u)
    def __pow__(self,n):
        if n<0:return R(self.v**(-n),self.u**(-n))
        return R(self.u**n,self.v**n)
    def series(self,n=1):
        if not self:return {}
        i=next(j for j,x in enumerate(self.v.coeffs())if x)
        z=Series(self.u.coeffs(),prec=n+i+1)/Series(self.v.coeffs()[i:],prec=n+i+1)
        return {j-i:s.Rational(str(x))for j,x in enumerate(z.coeffs())if x and j<=n+i}
    def val(self):
        def v(w):return next((j for j,x in enumerate(w.coeffs())if x),999)
        return v(self.u)-v(self.v)
b=R(P([0,1]))
@lru_cache(None)
def poch(m,a):
    # Gamma(m+a*b)/Gamma(1+a*b)
    if m>=1:return prod((k+a*b for k in range(1,m)),start=R(1))
    return prod((1/(k+a*b)for k in range(m,1)),start=R(1))
def gamma(args=(),den=()):
    R0=prod((poch(i,a)for i,a in args),start=R(1))
    for i,a in den:
        if i<=0 and a==0:return R(0),()
        R0/=poch(i,a)
    G=tuple(sum(a**n for i,a in args)-sum(a**n for i,a in den)for n in range(2,N+1))
    return R0,G
def combine(*args):
    return tuple(map(sum,zip(*[q for q in args if q])))
def beta(x,y):
    return gamma((x,y),((x[0]+y[0],x[1]+y[1]),))
@lru_cache(None)
def reg(g):
    p=[s.S.One]
    for n in range(1,N+1):
        p.append(s.expand(sum((p[n-j]*(-1)**j*s.zeta(j)*g[j-2]for j in range(2,n+1)),s.S.Zero)/n))
    return p
def norm():
    # e^(-3 gamma b) cos(pi b)/(2h Gamma(h)^2).
    # cos(pi b) = Gamma(1+b) Gamma(1-b)/(Gamma(1+2b) Gamma(1-2b)).
    r,g=gamma(((1,-1),),((1,1),(1,2),(1,-2)))
    return r/(2*(1+b)),g
def dot(a,b):return sum((x*y for x,y in zip(a,b)),R())
def put(D,key,v):
    if v:D[key]=D.get(key,R())+v
def mat(M):return Mat([[Q(str(q))for q in row]for row in M.tolist()])
def eye(n):return Mat([[int(i==j)for j in range(n)]for i in range(n)])

