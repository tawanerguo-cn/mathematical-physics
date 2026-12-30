"""Exact C projector for any polynomial in the six four-body invariants.
The output pair is (rational, coefficient of zeta(2)). No fit or quadrature.
"""
from fractions import Fraction as Q
from functools import lru_cache
from math import factorial,prod
from itertools import combinations
from v20vvrest_inv import summands

@lru_cache(65536)
def H(n,r=1):
    return sum((Q(1,i**r)for i in range(1,n+1)),Q(0))

def counts(a,b,P,V,R):
    # a = p+ell and b = n-ell, with a+b = V-2.
    assert a+b==V-2
    L=a+1
    J=V+1
    M=P+R+1
    assert L<J and M+2-L>=4
    s=Q(factorial(P)*factorial(R)*factorial(b+1),factorial(V))
    return L,J,M,s

@lru_cache(65536)
def energy(a,b,P,V,R):
    L,J,M,s=counts(a,b,P,V,R)
    D=Q((-1)**L*factorial(J-1),factorial(M)*factorial(J-L-1))
    A0=-D*(H(J-1)-H(J-L-1)+H(M))
    residual=A0
    Ak=D*Q(J*M,J-L)
    r=-D*H(J-1,2)
    # Subtract 1/(j+J) from every simple pole before summation.
    h=Q(0)
    for k in range(1,M+1):
        h+=Q(1,J+k-1)
        residual+=Ak
        r-=h*Ak
        Ak*=-Q((J+k)*k*(M-k),(J+k-L)*(k+1)**2)
    assert not residual
    return s*r,s*D

@lru_cache(65536)
def invariant(e):
    """Integrate one measured pair (12), with no symmetry multiplier."""
    u=v=Q(0)
    for w,a,b,P,V,R in summands(e):
        r,s=energy(a,b,P,V,R)
        u+=6*w*r
        v+=6*w*s
    return u,v

def tail(e,n):
    """Optional absolute remainder for j>=n in the equivalent hypergeometric sum."""
    if n<0:raise ValueError(n)
    t=Q(0)
    for w,a,b,P,V,R in summands(e):
        L,J,M,s=counts(a,b,P,V,R)
        rate=M+1-L
        t+=6*abs(w)*s*Q(1,rate*(n+J-1)**rate)
    return t

E=tuple(combinations(range(4),2))
def permuted(e,i,j):
    order=[i,j]+[k for k in range(4)if k not in (i,j)]
    return tuple(e[E.index(tuple(sorted((order[a],order[b]))))] for a,b in E)
def event(e):
    """Sum the six C-weighted pairs. Do not use on an already sixfold kernel."""
    return tuple(map(sum,zip(*(invariant(permuted(e,i,j))for i,j in E))))

def polynomial(terms,whole_event=False):
    """Directly accepts dict(flintsixpoly.terms())."""
    fn=event if whole_event else invariant
    a=b=Q(0)
    for e,t in terms.items():
        x,y=fn(tuple(map(int,e)))
        s=Q(str(t))
        a+=x*s
        b+=y*s
    return a,b

def scalar(label,n,e=(0,)*6):
    """Single truncated four-body form factor. No common filter or R4.
    Returns coefficients of 1,zeta(2),zeta(2)^2 for the measured pair."""
    from v20vvrest_poly import R,arithmetic,rational,chart
    X=R.gens()
    def piece(z):
        t=arithmetic(X,n,rational,z,chart(label))(*label).x
        pol=(R.constant(0)+t)*prod(q**k for q,k in zip(X,e,strict=True))
        return polynomial(dict(pol.terms()))
    a,b=piece(0)
    c,d=piece(1)
    return a,b+c-a,d-b

