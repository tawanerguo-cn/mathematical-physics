"""Small-z delta coefficient from the regulated all-pair moment and LP subtraction."""
from pathlib import Path
import json
import sympy as s
from functools import lru_cache
from math import comb
from endpoints import CF, F, total, v0, small
nu=s.symbols('nu')
ROOT=Path(__file__).resolve().parents[1]
Z,T,U,V=map(s.zeta,[2,3,4,5])
Q=s.Rational
def trunc(v,hi,lo=-3):
    v=s.expand(v)
    return sum(v.coeff(nu,i)*nu**i for i in range(lo,hi+1))

# Integral over A,B,u
@lru_cache(None)
def D(m,n,p):
    if m>n:return D(n,m,p)
    q=nu+p
    if n>=0:
        # A+B>=1, x=1-A, y=1-B. Expand (1-y)^n and integrate y first.
        J=sum((-1)**j*comb(n,j)/(s.rf(q+1,j+1)*(q+j+2+m))*s.factorial(j) for j in range(n+1))
    else:
        # u'=A+B-1. A ranges from u' to 1. J = integral u'^q times A-integral.
        assert m in (-1,-2) and n in (-1,-2)
        # D1(q) = int_0^1 -log(u) u^q/(1+u) du
        d1=Z/2-Q(3,2)*T*nu+Q(21,8)*U*nu**2
        for j in range(1,p+1):d1=1/(nu+j)**2-d1
        if (m,n)==(-1,-1):
            J=2*d1
        elif (m,n)==(-2,-1):
            # checked by integration by parts
            J=1/q-2*q*d1
        else:
            J=-1+2/q+2*q*(q-1)*d1
    return (1/((1+m+q)*(1+n+q))-J)/q

def inclusive():
    A,B,u=s.symbols('A B u')
    S=1-A-B+u
    M=A*B-u
    K=A+B
    v2=K**2-4*u
    ab=A*B
    Fm=M*(1/A**2+1/B**2)+2*(1+u)*S/ab
    avgN=v2*(2*Fm/5-2*S/(5*ab))-Q(2,5)*S*M*(2*u/ab-K**2/ab**2)
    h=(Q(1,2)-((1-A)**2+(1-B)**2+K**2/2)/4)*Fm-avgN/8
    h=s.Poly(s.expand(h*ab**2),A,B,u)
    return s.expand(sum(c*s.series(D(i-2,j-2,p),nu,0,2).removeO() for (i,j,p),c in h.terms()))

def beta0(p,q,d):
    """B(1+p*nu,1+q*nu)"""
    log=sum(s.zeta(k)*(-nu)**k/k*(p**k+q**k-(p+q)**k) for k in range(2,d+1))
    return trunc(sum(log**j/s.factorial(j) for j in range(d//2+1))*
                sum((-(p+q)*nu)**j for j in range(d+1)),d)

def ss():
    # Generate z D_SS /z^nu = f + g log z
    l=s.symbols('l')
    f=g=0
    for n,t in [(2,1),(3,-1),(4,1)]:
        # C0+C1*L + (2-12*P)(A0+A1*L), L= -log(zP)
        c0,c1,a0,a1= (0,4,-3,1) if n!=4 else (-4,2,-1,Q(1,2))
        for i,aa,bb in [(0,c0+2*a0,c1+2*a1),(1,-12*a0,-12*a1)]:
            M=beta0(1,1,4)
            ratio=s.rf(1+nu,1+i)**2/s.rf(2+2*nu,2*i+2)
            M=trunc(M*s.series(ratio,nu,0,5).removeO(),4)
            q=t*sum((-2*nu)**k/n**(k+1) for k in range(4))
            f+=q*(aa*M-bb*M.diff(nu))
            g-=q*bb*M
    return trunc(f,2)/2,trunc(g,3)/2
if __name__=='__main__':
    print(inclusive())
    print(ss())
