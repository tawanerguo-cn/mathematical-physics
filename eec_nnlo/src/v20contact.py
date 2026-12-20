"""Endpoint finite parts of the angular Mellin transform.

[u^0][b^j] M(alpha0 +/- u,b) = [x^j u^j] M(alpha0 +/- u, xu).
Rational contractions are exact. Arb evaluates the zeta and log prefactors.
"""
from v20mellin import *
from flint import fmpq_series as QS, arb_series as AS, arb,ctx
from v20horn import rational_part,tail
from math import factorial
def logcoeff(n,k):
    # log Gamma(n+t)-log Gamma(n), Euler terms cancel exactly.
    h=sum((Q(1,j**k)for j in range(1,n)),Q(0))
    return arb(h)if k==1 else (-1)**k*(arb(k).zeta()-arb(h))/k
def ts_scale(B,side,dc,cap):
    """Taylor series in u whose coefficients are jets in x=b/u."""
    x=AS([0,1],prec=cap);J=3 if B.cut=='UV'else 4
    sig=1-2*side
    base=arb(2*factorial(1-side))/factorial(4-side)
    base*=prod(arb(m)**(-p) for m,p in zip(B.mass,B.power))
    if B.cut!='RV':base/=2
    c=[AS([base],prec=cap)];L=[None]
    lm=sum(arb(m).log()*v for m,v in zip(B.mass,B.rate))
    for k in range(1,dc+1):
        t=logcoeff(3,k)*(2*x)**k-logcoeff(1,k)*x**k
        t+=logcoeff(2-side,k)*(x-sig)**k-logcoeff(5-side,k)*((J+1)*x-sig)**k
        t+=x**k*((-1)**k)/k
        if B.cut=='RV' and k%2==0:t-=x**k*(2**k-1)*arb(k).zeta()/(k//2)
        if k==1:t-=lm*x
        L.append(t)
        c.append(sum(i*L[i]*c[k-i]for i in range(1,k+1))/k)
    return c
def jet_rat(P,S,w,side,pol,j):
    """Return the regular jets after explicitly extracting u^-r x^-h."""
    sig=1-2*side
    K=[(p+(side-2)*d,s-d,sig*d)for p,s,d in zip(P,S,w)]
    r=sum(a==0 for a,b,c in K)
    h=sum(a==0 and c==0 for a,b,c in K)
    if j+h<0:return None
    cap=h+j+1;dc=r+j
    if cap>ctx.cap:raise ValueError('increase flint.ctx.cap')
    x=QS([0,1],prec=cap);one=QS([1],prec=cap)
    T=[x**k*pol[k] if k<len(pol) else QS([],prec=cap)for k in range(dc+1)]
    for a,b,c in K:
        if a:
            # Divide by a+(c+b*x)u, constant term first.
            T[0]/=a
            for k in range(1,dc+1):
                T[k]=(T[k]-(c+b*x)*T[k-1])/a
        else:
            if c:q=one/(c+b*x)
            elif b:q=one/b
            else:raise ArithmeticError('a zero exponent for all regulator values')
            T=[t*q for t in T]
    return r,h,T
def fp(B,w,N,side,j=0,coeffs=None):
    """Endpoint side 0 or 1, coefficient b^j of the open-angle cut.
    For the four-body T4 contribution to UV use j=1 then apply beta0.
    """
    assert side in (0,1)
    if coeffs is None:coeffs=contract(B,N)
    groups={}
    for P,pol in coeffs.items():
        jet=jet_rat(P,B.slope,w,side,pol,j)
        if jet is None:continue
        r,h,v=jet
        if (r,h)not in groups:groups[r,h]=v
        else:groups[r,h]=[t+u for t,u in zip(groups[r,h],v)]
    out=arb(0)
    for (r,h),v in groups.items():
        s=ts_scale(B,side,r+j,h+j+1)
        for k,t in enumerate(v):
            out+=sum(arb(a)*s[r+j-k][h+j-i]for i,a in enumerate(t.coeffs()))
    return out
