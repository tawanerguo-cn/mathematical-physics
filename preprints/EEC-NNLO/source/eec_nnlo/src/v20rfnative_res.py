"""S descendant only: the exceptional j=-1 bubble has a real rho pole.
Compute residue and change of finite part by two Beta integrals. The final
division by D(b,0) is left to v20rfnative_exact.final.
"""
from collections import defaultdict, Counter
from functools import lru_cache
import sympy as s
from v20rfnative import b,one,series,Q,Rat,cap
from v20jetmix_exact import gamma_ratio,mul

def exception(x,d):
    if d[-1]!=-1 or sum(d)-x[2]<1:return False
    if d[1]+d[3]-1>=sum(d)-x[2]-1:return False
    assert d[1]+d[3]==0 and sum(d)-x[2]==1 and x[3]==-1,(x,d)
    return True

def vec(a):
    return [s.Rational(str(a[j])) for j in range(cap)]
def psi(n,q):
    """b[psi(n+q b)+EulerGamma]."""
    y=-one/q if n==0 else sum((b/(j+q*b)for j in range(1,n)),series())
    return [v+(s.zeta(j)*(-q)**(j-1)*(-1) if j>=2 else 0)for j,v in enumerate(vec(y))]
def cot(q):
    return [s.Rational(1,q)if not j else -2*q**(j-1)*s.zeta(j)if j%2==0 else 0
            for j in range(cap)]

def prod(n,q):
    x=one
    for j in range(1,n):x=x*(j+q*b)
    return x

@lru_cache(None)
def kernel(x,n):
    a=x+3+n;d=7+n-a
    assert a>0 and d>0
    # Multiply the two Beta functions, two angular bubbles and K prefactor
    # by b^3 to obtain this regular Taylor series.
    rational=-4*(-1)**n*prod(6,6)*prod(a,4)*prod(d,4)/(prod(6,8)*prod(7+n,8)*(1+b))
    B=mul(vec(rational),gamma_ratio((-1,-2,2,6,4,4),(8,8)))
    g=[cot(1),cot(2),psi(6,6),psi(6,8),psi(a,4),psi(7+n,8)]
    # b times the log derivative at rho=0. psi(2b) in the w bubble cancels
    # the beta integral's -psi(2b). Derivative of 1/D added separately.
    dlog=[g[0][i]+g[1][i]-g[2][i]+2*g[3][i]-g[4][i]+g[5][i]
          for i in range(cap)]
    return B,dlog

def resonances():
    from v20rfamix_base import rows,denominator
    assert not (denominator('S',b,b)*(5+7*b)-denominator('S',b)*(5+5*b))
    tab=defaultdict(series);counts=Counter()
    for I,J,l,P in rows('S',True):
        if I!=(7,13):continue
        assert not J and l==1
        for c,j,x,d,v,q,o in P:
            if not exception(x,d):continue
            n=d[0]+d[2]-1
            counts[c,o]+=1
            if o<=1:tab[c,x[1],n,o]+=Rat([0]*j+[Q(v,q)],prec=cap)
    out={}
    for c in sorted({k[0]for k in tab}):
        pole=[s.S.Zero]*cap;finite=pole[:]
        for i,x,n in sorted({k[:3]for k in tab if k[0]==c}):
            B,dlog=kernel(x,n)
            p=tab[c,x,n,0];q=tab[c,x,n,1]+2*p/(5+7*b)
            v=mul(B,vec(p))
            w=mul(v,dlog);z=mul(B,vec(q))
            for j in range(cap-2):
                pole[j+2]+=v[j];finite[j+2]+=z[j]
            for j in range(cap-1):finite[j+1]+=w[j]
        out[c]=dict(pole=list(map(s.expand,pole)),contact=list(map(s.expand,finite)),
                    count=counts[c,0],linear=counts[c,1])
    return out

if __name__=='__main__':
    for c,v in resonances().items():print(c,v)


