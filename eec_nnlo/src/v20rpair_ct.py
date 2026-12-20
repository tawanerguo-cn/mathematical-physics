"""Explicit rational kernel of (6) on an affine simplicial cone.

A cone can be supplied as a vertex, a tuple of steps, and a rational
weight.  Every index increments by a nonnegative integer. Coordinates of
a step are (z degree, multiplier, numerator factorials, denominator
factorials). There is no need to expand factorials before forming the CT.
"""
from dataclasses import dataclass
from math import factorial,prod
import sympy as s
@dataclass(frozen=True)
class Term:
    degree:int
    weight:object
    top:tuple
    bot:tuple
    def __post_init__(self):
        if not all(type(i)==int and i>=0 for i in (*self.top,*self.bot,self.degree)):
            raise ValueError("non-negative affine coefficients required")
    def advance(self,R,m):
        return Term(self.degree+m*R.degree,self.weight*R.weight**m,
           tuple(x+m*y for x,y in zip(self.top,R.top,strict=True)),
           tuple(x+m*y for x,y in zip(self.bot,R.bot,strict=True)))
    def value(self):
        return self.weight*s.Rational(prod(factorial(t)for t in self.top),
                             prod(factorial(t)for t in self.bot))
@dataclass(frozen=True)
class Cone:
    origin:Term
    steps:tuple
    def __post_init__(self):
        for x in self.steps:
            assert x.degree>0 and sum(x.top)==sum(x.bot)
            assert len(x.top)==len(self.origin.top)and len(x.bot)==len(self.origin.bot)
    def shape(self):
        o=self.origin
        r=max(1,len(o.top),1+sum(o.bot)-sum(o.top))
        q=r-1+sum(o.top)-sum(o.bot)
        return r,q
    def rational(self):
        z=s.Symbol('z')
        r,q=self.shape()
        t=s.symbols('t0:'+str(r))
        u=s.symbols('u0:'+str(len(self.origin.bot)+1))
        def mon(x):
            return x.weight*z**x.degree*prod(w**i for w,i in zip(t,x.top))*prod(w**(-i) for w,i in zip(u[1:],x.bot))
        v=factorial(q)*u[0]**(-q)*mon(self.origin)/(1-sum(u))
        return t,u,v/prod(1-mon(w)for w in self.steps)
    def series(self,M):
        # Extract z^n by the multinomial coefficient and integrate over the simplex.
        r,q=self.shape()
        result=[s.S.Zero]*(1+M)
        def evaluate(x,i):
            if i==len(self.steps):
                D=r-1+sum(x.top)
                assert D==sum(x.bot)+q
                simplex=s.Rational(prod(factorial(n)for n in x.top),factorial(D))
                mult=factorial(D)//(factorial(q)*prod(factorial(n)for n in x.bot))
                v=factorial(q)*x.weight*simplex*mult
                assert v==x.value()
                result[x.degree]+=v
                return
            a=self.steps[i]
            for k in range((M-x.degree)//a.degree+1):
                evaluate(x.advance(a,k),i+1)
        evaluate(self.origin,0)
        return result
def harmonic(h):
    """One true family in the outer Gauss expansion, H_n^(h) n!/(n+3)!."""
    origin=Term(1,1,(1,)+(0,)*h,(4,)+(1,)*h)
    a=Term(1,1,(1,)*(1+h),(1,)*(1+h))
    b=Term(1,1,(1,)+(0,)*h,(1,)+(0,)*h)
    return Cone(origin,(a,b))
def test(M=15):
    data={}
    for h in range(1,5):
        G=harmonic(h)
        p=G.series(M)
        assert all(v==s.harmonic(n,h)/s.rf(n+1,3)for n,v in enumerate(p))
        t,u,R=G.rational()
        data[h]={'kernel':str(R),'simplex':list(map(str,t)),'CT':list(map(str,u)),'tested_through':M}
    return data
if __name__=='__main__':
    import v20rfseven_guard as guard
    guard.install(930)
    import json
    from v20input import results
    (results/'v20rpair_ct_test.json').write_text(json.dumps(test(),indent=2)+'\n',encoding='utf8')
