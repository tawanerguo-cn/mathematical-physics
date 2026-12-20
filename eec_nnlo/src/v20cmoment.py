"""C-parameter moment after eliminating the angular coordinate analytically.
Works with both signs of a Mellin cone and no angular/fan integration.
The optional bound is a mathematical truncation estimate at the specified
generic b. It does not include floating point roundoff or the Horn tail.
"""
from v20mellin import *

@lru_cache(None)
def weuler(K):
    """Exact numerators, denominator 2**K. Euler's alternating transform."""
    y=1<<K;vals=[]
    for i in range(K):
        y-=comb(K,i)
        vals.append(y)
    assert vals[-1]==1
    return vals

def nstart(P,S,w,b):
    h=1+b
    n=6
    if not any(w) or min(w)*max(w)<0:raise ValueError('not a Mellin cone')
    while True:
        offset=-(1+h+n) if min(w)<0 else n-h
        if all(not k or mp.re(p+s*b+k*offset)>0 for p,s,k in zip(P,S,w)):return n
        n+=1

def cterm(P,S,w,b,J,K=120,with_tail=False):
    """6 integral dz z(1-z) inverse of one rational term before gamma_scale.
    Generic b only. Use a circle around b=0 for Laurent coefficients.
    """
    h=1+b
    if not 0<abs(b)<mp.mpf('0.125') or K<1:raise ValueError((b,K))
    M=nstart(P,S,w,b)
    pos=max(w)>0
    P=tuple(p+s*b for p,s in zip(P,S))
    def L(x):return 1/prod(p+k*x for p,k in zip(P,w))
    def bound(x,u,A):
        # Normalized beta( u , J ) times power moments on the unit cube.
        assert mp.re(u)>0 and mp.re(J)>0
        m=abs(A/mp.beta(u,J))*mp.beta(mp.re(u),mp.re(J))
        return m/prod(mp.re(p+k*x)if k else abs(p)for p,k in zip(P,w))
    a=mp.beta(h if pos else 1+h,J)
    if pos:d=mp.gamma(1+h)*mp.gamma(-h)
    theta=weuler(K)
    values=[]
    for n in range(M+K):
        if pos:
            t=a*L(n-h)+d*L(n)
            if with_tail and n==M:
                err=bound(n-h,n+1-h-J,a)+bound(n,n+1-J,d)
            a*= (n+1-h-J)/(n+1-h)
            d*= (n+1-J)/(n+1)
        else:
            t=a*L(-n-1-h)
            if with_tail and n==M:err=bound(-n-1-h,n+1+h,a)
            a*= (n+1+h)/(n+1+h+J)
        if n>=M:t=t*theta[n-M]/(1<<K)
        values.append(-t if n&1 else t)
    v=6*mp.fsum(values)
    return (v,6*err/(1<<K)) if with_tail else v

def cmoment(B,w,N,b,K=120,coeffs=None,with_tail=False):
    J=3+(3 if B.cut=='UV'else 4)*b
    if coeffs is None:coeffs=contract(B,N)
    s=gamma_scale(B,b)
    v=[];e=[]
    for p,q in coeffs.items():
        t=scalar(q,b)
        c=cterm(p,B.slope,w,b,J,K,with_tail)
        if with_tail:c,err=c;e.append(abs(t)*err)
        v.append(c*t)
    x=s*mp.fsum(v)
    return (x,abs(s)*mp.fsum(e))if with_tail else x
