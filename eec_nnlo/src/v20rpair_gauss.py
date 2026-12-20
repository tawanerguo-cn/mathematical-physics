"""A common two-solution Gauss system for the entire outer Beta map."""
from functools import lru_cache
from math import factorial
import sympy as s
from v20rpair_sum import b,mellin_to_x,results,colors
import json
z=s.symbols('z')
J=3+4*b
y=1+3*b
@lru_cache(None)
def pair(p):
    """z^p times the p-th Gauss block, divided by B(1+3b,J).
    Coefficients multiply the p=1 2F1 and its ordinary z derivative.
    """
    if p==1:return z,s.S.Zero
    if p==2:return s.S.Zero,z**2/y
    # z(1-z)H_{p+1}'' + (J+y+p - [2(y+p)+1]z)H_{p+1}' - (y+p)^2 H_{p+1} = 0.
    n=p-3
    B=J+y+n-(2*(y+n)+1)*z
    U=pair(p-2);V=pair(p-1)
    return tuple(s.cancel(((y+n)*z*a-B*c)/((y+n+1)*(1-z)))for a,c in zip(U,V))
def gauss(p):
    a=p+3*b
    return s.beta(a,J)*s.hyper([a,a],[a+J],z)
@lru_cache(None)
def entry(N,p):
    """[z^N] (1-z)^b z^p B(p+3b,J)*2F1(...) divided by B(p+3b,J)."""
    a=p+3*b
    if N<p:return s.S.Zero
    return s.cancel(sum((-1)**(N-p-k)*s.ff(b,N-p-k)/factorial(N-p-k)*
                          s.rf(a,k)**2/(factorial(k)*s.rf(a+J,k)) for k in range(N-p+1)))
@lru_cache(None)
def old_entry(N,p):
    a=p+3*b
    return s.cancel(sum((-1)**k*s.rf(J,k)*s.rf(a,k)/(factorial(k)*s.rf(a+J,k))*
                    s.rf(p+k+2*b,N-p-k)/factorial(N-p-k)for k in range(N-p+1)))

# H_w defined by 0=dt/t, 1=dt/(1-t), all nonempty words end in 1.
R=s.Rational
def put(T,p,w,v):
    if v:T[p,w]=T.get((p,w),0)+v
def blend(T,X,c=1,off=0):
    for (p,w),v in X.items():put(T,p+off,w,c*v)
def tidy(T):return {k:v for k,v in T.items()if v}
@lru_cache(None)
def primitive(m,w,den=0):
    """Integral of t^(m-1) H_w(t)/(1-t)^den between 0 and z."""
    if den:
        assert m>=1
        T={(0,(1,)+w):s.S.One}
        for k in range(1,m):blend(T,primitive(k,w),-1)
        return tidy(T)
    assert m>0 or (m==0 and w)
    if not m:return {(0,(0,)+w):s.S.One}
    T={(m,w):R(1,m)}
    if w:blend(T,primitive(m+w[0],w[1:],w[0]),-R(1,m))
    return tidy(T)
@lru_cache(None)
def Rwords(h):
    if not h:return {():1}
    T={}
    for l in range(1,h+1):
        coef=-1 if l==1 else 16*(-7)**(l-2)
        for w,c in Rwords(h-l).items():T[(0,)*(l-1)+(1,)+w]=coef*c
    return T
@lru_cache(None)
def hpl(h):
    """[b^h] Γ(1+7b)/Γ(1+3b)^2 * K in the basis z^p H_w."""
    out={}
    for j,pref in [(1,R(1,2)),(2,-1),(3,R(1,2))]:
        for d in range(h+1):
            T={}
            for w,c in Rwords(d).items():blend(T,primitive(j,w,1),c,-j)
            for _ in range(h-d):
                V={}
                for (k,w),c in T.items():blend(V,primitive(j+k,w),c,-j)
                T=V
            blend(out,T,pref*(-7)**(h-d))
    return tidy(out)

@lru_cache(None)
def Hcoeff(w,n):
    if not w:return int(n==0)
    if n<=0:return 0
    if w[0]==0:return R(1,n)*Hcoeff(w[1:],n)
    return R(1,n)*sum(Hcoeff(w[1:],j)for j in range(n))
@lru_cache(None)
def jet(n,h):
    """The exact integer-product recurrence, independent of the HPL primitive."""
    if n<0:return 0
    if n==0:
        v=[s.S.One]+[s.S.Zero]*h
        for j in range(1,4):
            for k in range(h+1):v[k]=R(v[k]-(7*v[k-1]if k else 0),j)
        return v[h]
    return jet(n-1,h)*R(n,n+3)+(
        (6*jet(n-1,h-1)-7*jet(n,h-1))*R(1,n+3)if h else 0)+(
        9*jet(n-1,h-2)*R(1,n*(n+3))if h>=2 else 0)
def check(M=18,cap=4):
    checks=0
    for h in range(cap+1):
        D=hpl(h)
        for n in range(-3,M+1):
            u=sum(c*Hcoeff(w,n-p)for(p,w),c in D.items())
            assert u==jet(n,h),(n,h,u,jet(n,h))
            checks+=1
    for N in range(1,7):
        for p in range(1,N+1):
            assert not s.cancel(entry(N,p)-old_entry(N,p)),(N,p)
            checks+=1
    return checks
if __name__=='__main__':
    from v20rfseven_guard import install
    install(930)
    out={'series':'[b^h] Gamma(1+7b)/Gamma(1+3b)^2 K(z,b)',
         'basis':'z^p H_word, 0=dt/t, 1=dt/(1-t)',
         'checks':check(),'hpl':{h:[[p,''.join(map(str,w)),str(c)]for (p,w),c in sorted(hpl(h).items())]for h in range(5)}}
    (results/'v20rpair_gauss.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf8')
    print(out['checks'],[len(t)for t in out['hpl'].values()])
