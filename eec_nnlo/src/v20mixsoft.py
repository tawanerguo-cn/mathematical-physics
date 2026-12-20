"""Three-leg eikonal moments of any lightlike monomial weight.
b below is an exponent, not a dimension shift. All arguments except nu are real.
"""
from mpmath import mp
from functools import lru_cache
from pathlib import Path
import numpy as np
import json
ROOT=Path(__file__).resolve().parents[1]
def canonical(a,b,c,A,B):
    # A multiplies the Sudakov coordinate with exponent a.
    if A>B:a,b,A,B=b,a,B,A
    return tuple(mp.mpf(x)for x in (a,b,c,A,B))
def exact(nu,a,b,c,A,B):
    """e^(gamma_E R nu) times the two complex Gaussian integrals."""
    a,b,c,A,B=canonical(a,b,c,A,B)
    a*=nu;b*=nu;c*=nu
    r=A/B;R=a+b+c
    assert min(A,B)>0
    g=mp.gamma
    u=g(a)*g(b+c)*mp.hyper([a,-c,-c],[1,1-b-c],-r)
    v=(g(R)*g(1-b-c)*g(1+c)*g(1+b)/
       (g(1+b+c)*g(1-c)*g(1-b))*c/((b+c)*b))
    v*=r**(b+c)*mp.hyper([R,b,b],[1+b+c,1+b+c],-r)
    return mp.exp(mp.euler*R)*B**c*(u+v)
@lru_cache(None)
def powers(n):
    # w=s/(1+s), H_{1}(-s)=log(1-w). Entries include w^0.
    def nextrow(v):
        s=mp.zero;out=[s]
        for i in range(1,n+1):
            s+=v[i];out.append(s/i)
        return out
    s=mp.zero;v=[s];d=[s]
    for i in range(1,n+1):
        v.append(-mp.one/i);d.append(s/i);s+=mp.one/i
    a=nextrow(nextrow(v))
    return a,nextrow(a),nextrow(nextrow(d))
def hpl(s,n=None):
    if n is None:n=int(mp.dps*3.5+18)
    w=s/(1+s)
    return tuple(mp.polyval(p[::-1],w) for p in powers(n))
def jet(a,b,c,A,B,extra=0):
    """Coefficients nu^-2 through nu^2. extra adds exp(nu*extra)."""
    a,b,c,A,B=canonical(a,b,c,A,B)
    r=A/B;R=a+b+c
    x=mp.log(B)*c+extra
    y=x+(b+c)*mp.log(r)
    def ex(p,L,Q):
        z=[p,L*p]
        c=[mp.zero,L]+[(-1)**i*mp.zeta(i)*Q(i) for i in [2,3,4]]
        for j in range(2,5):z.append(mp.fsum(c[i]*z[j-i]for i in range(1,j+1))/j)
        return z
    p=ex(1/(a*(b+c)),x,lambda i:a**i+(b+c)**i)
    q=ex(c/(R*b*(b+c)),y,lambda i:R**i+((-1)**i-1)*((b+c)**i-b**i-c**i))
    J=[e+f for e,f in zip(p,q)]
    L3,L4,L31=hpl(r)
    J[3]+=c*L3
    J[4]+=c*((a+b-c)*L31+(c-2*b)*L4+(x+b*mp.log(r))*L3)
    return J
def three(H,A,B):
    """a,b are quarks, i hard gluon. H=s_ab, A=s_ai, B=s_bi.
    Full mixed radiation weight rho_i^(nu/2) rho_l^(nu/2) s_il^nu.
    """
    H,A,B=map(mp.mpf,(H,A,B))
    k=mp.log(A*B)/2-mp.log(H)
    def ai(A,B):return jet('.5',1,'.5',B,H,k+mp.log(A)*mp.mpf('1.5'))
    neg=jet('.5','.5',1,B,A,k+mp.log(H))
    return [u+v-w for u,v,w in zip(ai(A,B),ai(B,A),neg)]
