"""Fixed-angle moments of every polynomial in the six massless four-body invariants.

The measured pair is 12, no additional permutation or color factor.
For rational z the answer is r + q*log(1-z), with r,q rational.
"""
from fractions import Fraction as Q
from functools import lru_cache
from math import comb
from mpmath import mp

def beta(i,j):
    return Q(1,(i+j-1)*comb(i+j-2,i-1))

@lru_cache(4096)
def angular(a,b,c,d):
    """Coefficients of h^ell (1-h)^(c+d-ell), unnormalised Bernstein basis."""
    n=c+d
    coeff=[Q(0)]*(n+1)
    for k in range(n+1):
        w=beta(a+n-k+1,b+k+1)
        p=[(i,(-1)**i*comb(c,i)*comb(d,k-i))for i in range(max(0,k-d),min(k,c)+1)]
        for i,u in p:
            for j,v in p:coeff[d-k+i+j]+=u*v*w
    return tuple(coeff)

@lru_cache(32768)
def energy(z,P,V,R):
    """x first, then t=1-z*y in the remaining incomplete beta integral."""
    z=Q(z)
    if not 0<z<1:raise ValueError('need 0<z<1')
    u=1-z
    n=P+R+1
    cs=[Q(0)]*(V+n+1)
    for j in range(n+1):
        q=comb(n,j)*(-u)**(n-j)
        for i in range(V+1):cs[i+j]+=q*(-1)**i*comb(V,i)
    t=Q(0)
    for i,a in enumerate(cs):
        k=i-V
        if k:t+=a*(1-u**k)/k
    w=beta(P+1,R+1)/z**(V+n+1)
    return w*t,-w*cs[V]

def canonical(e):
    p,a,b,c,d,q=e
    if min(e)<0 or not all(int(x)==x for x in e):raise ValueError('nonnegative integer powers required')
    if a+b<c+d:a,b,c,d=c,d,a,b
    return p,a,b,c,d,q

def summands(e):
    p,a,b,c,d,q=canonical(e)
    m=a+b;n=c+d
    for h,w in enumerate(angular(a,b,c,d)):
        if w:yield w/2,p+h,n-h,p+m+2,p+n+2,q+h

@lru_cache(65536)
def invariant(z,e):
    """Rational coefficient pair of an invariant monomial, in 12,13,14,23,24,34 order."""
    z=Q(z);r=s=Q(0)
    for t,a,b,P,V,R in summands(e):
        w=t*z**a*(1-z)**b
        h,k=energy(z,P,V,R)
        r+=w*h;s+=w*k
    return r,s

def polynomial(z,terms):
    """terms is a dict {nonnegative exponent tuple: rational coefficient}."""
    r=s=Q(0)
    for e,t in terms.items():
        h,k=invariant(Q(z),tuple(map(int,e)))
        r+=Q(str(t))*h;s+=Q(str(t))*k
    return r,s

def evaluate(z,e,digits=30):
    """Hypergeometric form for nonrational angles, also suitable for large powers."""
    def conv(x):return mp.mpf(x.numerator)/x.denominator
    with mp.workdps(digits+18+sum(e)):
        z=mp.mpf(str(z))
        if not 0<z<1:raise ValueError('need 0<z<1')
        return mp.fsum(conv(w)*z**a*(1-z)**b*conv(beta(P+1,R+1)*beta(V+1,P+R+2))*
                       mp.hyp2f1(V+1,V+1,V+P+R+3,z)
                       for w,a,b,P,V,R in summands(e))

def elementary(z,e,digits=30):
    z=Q(z)
    a,b=invariant(z,tuple(e))
    def cv(x):return mp.mpf(x.numerator)/x.denominator
    with mp.workdps(digits+16+len(str(abs(a.numerator)))+len(str(abs(b.numerator)))):
        return cv(a)+cv(b)*mp.log1p(-cv(z))
