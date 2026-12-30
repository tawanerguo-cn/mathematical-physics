"""Integrate the full independent-sphere double-face J_D/u^2 (u=-eps).
This is a specific summand in a subtraction, not a physical pole sum.
"""
from pathlib import Path
from functools import lru_cache
from math import log, pi, ceil
import json
import numpy as np
from scipy.special import beta, digamma, polygamma, spence
root=Path(__file__).resolve().parents[1]
cols=('FFF','FFA','FAA','FFf','FAf','S')
Z2=pi*pi/6
soft=np.array([2.,2.,0.])
coef=np.array([[-3,3,0,0],[-4,6,-4,2],[2,-6,8,-4]],float)
d=coef@(1/np.arange(1.,5.))
der=np.array([.5,0,1/3])
elog=-coef@(np.cumsum(1/np.arange(1.,5.))/np.arange(1.,5.))
pairs=[(0,0,0,0),(1,2,1,0),(1,1,0,1),(3,2,2,0),(3,1,0,2)]
def hard(c):
    # Coefficients of 1 and u in N_c/(h A B), h=1+u
    a,b=(c+1)%3,(c+2)%3
    for i,j,k in ((c,-1,(2,0)),(a,a,(1,1)),(b,b,(1,1)),(a,b,(0,2))):
        v=[0,-1,-1]
        v[0],v[c]=v[c],v[0]
        v[i]+=1
        if j>=0:v[j]+=1
        yield v,k
def analytic(z,n=None):
    """Euler power series in z. n is the number of retained modes."""
    if not 0<z<1:raise ValueError('open angle only')
    if n is None:n=16+ceil(52/(-log(z)))
    k=np.arange(float(n))
    w=z**k
    safe=np.maximum(k,1.)
    li=(k!=0)/safe**2
    er=sum(coef[:,i-1,None]*(1/i-beta(i,k+1)) for i in range(1,5))/safe
    # E(zt)-E(0), Li2(zt) with m copies of 1/(1-zt)
    @lru_cache(None)
    def series(m):
        modes=np.vstack([li,er])
        for _ in range(m):modes=np.cumsum(modes,axis=1)
        C=np.ones(n)
        for j in range(1,m):C*=1+k/j
        mean=digamma(m)-digamma(m+k)
        return C,mean,polygamma(1,m+k)-polygamma(1,m),modes/C
    @lru_cache(None)
    def moments(i,j,l):
        a,b,m=3+i+j,3+i+l,3+i+j
        C,L,V,modes=series(m)
        # Expectations of logarithms of t and 1-t in each Euler moment
        A,B=a+k,b
        U=digamma(A+B)
        t=digamma(A)-U
        r=digamma(B)-U
        cov=-polygamma(1,A+B)
        var=polygamma(1,A)+polygamma(1,B)+4*cov+V
        J=log(1-z)+t-L
        D=J+r
        F=log(z/(1-z))+2*D
        v=w*C*beta(A,B)*(z**i*(1-z)**j/2)
        return np.array([np.sum(v),v@F,v@(F*F+4*var),v@D,
                         v@(F*D+2*var),v@(J*r+cov),
                         v@(modes[0]+(L*L+V)/2),*(modes[1:]@v)])
    out=np.zeros((6,3))
    for target,c,p,q in pairs:
        a,b=soft[p],soft[q];D=b*d[p]+a*d[q]
        for (i,j,l),(h0,h1) in hard(c):
            I,F,F2,T,FT,JK,M,*E=moments(i,j,l)
            flip=moments(i,l,j)
            v0=a*b*I/2
            v1=(a*b*(F+T)+D*I)/2
            v2=(a*b*((F2-7*Z2*I)/4+FT/2+JK-3*Z2*I+M+flip[6])+
                D*F/2+d[p]*d[q]*I+b*((elog[p]+der[p]/2)*I+E[p])+
                a*((elog[q]+der[q]/2)*I+flip[7+q]))
            # ln K and ln J under the same monomial
            A,B=3+i+j+k,3+i+l
            C,L,_,_=series(3+i+j)
            W=w*C*beta(A,B)*(z**i*(1-z)**j/2)
            K=W@(digamma(B)-digamma(A+B))
            v2+=b*d[p]*K+a*d[q]*(T-K)
            out[target]+=[h0*v0,h0*v1+h1*v0,h0*v2+h1*v1]
    return out
