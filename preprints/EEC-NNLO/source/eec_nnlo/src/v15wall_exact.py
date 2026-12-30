"""Independent analytic highest two moment poles, denominator partial fractions."""
from functools import lru_cache
import sympy as s
@lru_cache(None)
def monomial(i,j):
    # integrals x^(i-1)y^(j-1) times (1,log H,log J,log K)
    if i==j==0:return s.Matrix([s.zeta(2),-3*s.zeta(3),-2*s.zeta(3),-2*s.zeta(3)])
    if j==0:
        m=monomial(0,i)
        return s.Matrix([m[0],m[1],m[3],m[2]])
    v=s.zeros(4,1)
    for k in range(j):
        a=s.Integer(i+k+1);b=s.Integer(k+1)
        v+=s.binomial(j-1,k)*(-1)**k/(a*b)*s.Matrix([1,-1/a-s.harmonic(b),-s.harmonic(a),-1/a-1/b])
    return v
def run():
    x,y=s.symbols('x y')
    H=x+y-1;J=1-x;K=1-y
    def integrate(p):
        v=s.zeros(4,1)
        for (i,j),k in s.Poly(p,x,y).terms():v+=k*monomial(i,j)
        return v
    def row(p,q,d):
        a,b,c,e=integrate(p)
        return [s.expand(2*a),s.expand(2*(b+2*c+2*e+integrate(q)[0])+d*a)]
    a=row(H*(x*x+y*y),H*(J+K)**2,-3)
    b=row(2*K*((1-H)**2+x*x),2*K*(H+J)**2,-s.Rational(10,3))
    return [a,b,[0,b[0]/3]]
if __name__=='__main__':print(run())
