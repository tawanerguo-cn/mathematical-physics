"""Positive projective Gaussian map. First full RRg tensor row for detectors 1,2."""
from pathlib import Path
from functools import lru_cache
from mpmath import mp
import sympy as S
import numpy as np,json
root=Path(__file__).resolve().parents[1]
h,x,y,e,k,l,s,q=S.symbols('h x y e k l s q')
vars0=(x,y,e,k,l,s,q)
@lru_cache(None)
def terms():
    # detectors 1,2. spectator indices 0,1,2 correspond to 3,4,5.
    r=[x*y,(1-x)*y,1-y]
    n=2*h+1
    ia=(1-e)*(1-k);id=1-l
    I=[s*u+(q*l if i==2 else 0) for i,u in enumerate(r)]
    J=s*r[2]
    M=[s*(s*u*r[2]+(q*u if i==2 else 0)) for i,u in enumerate(r)]
    def term(ids,I=I,J=J,M=M):
        m=len(ids)
        return (-1)**(m+1)*S.rf(n,m+1)*J*S.prod(I[i]for i in ids)+(-1)**m*S.rf(n,m)*sum(M[i]*S.prod(I[j]for j in ids if i!=j)for i in ids)
    def edge(i,ids,extra=False):
        # differential in edge (i,5); c34 can be varied separately.
        K=S.Symbol('K')
        a=(1-K)*e/r[0] if i==0 else 0
        a+=(K*e+k*(1-e))/y
        d=-l/r[2]
        z=[s*(int(j==i)-int(j==2)-(1-2*i)*(1-2*j)*K*r[1-i]/y*int(j<2))for j in range(3)]
        w=r[i]*r[2]
        trace=s*(r[i]+r[2]-K*r[1-i]*r[2]/y)
        # Derivatives of C/DXY, Rd/DY, (Ra)_5/DX, R_i5/DXY
        dc=-q*w*a*d
        di=[-q*w*u*d for u in z]
        dj=-q*w*z[2]*a
        dm=[-q*w*u*z[2] for u in z]
        A0=S.prod(I[j] for j in ids)
        A1=sum(di[j]*S.prod(I[m] for m in ids if m!=j)for j in ids)
        P0=J*A0
        P1=J*A1+dj*A0
        R0=sum(M[j]*S.prod(I[m] for m in ids if m!=j)for j in ids)
        R1=sum(dm[j]*S.prod(I[m] for m in ids if m!=j)+M[j]*sum(di[m] for m in ids if m!=j) for j in ids)
        m=len(ids)
        if ids==[0,0]:
            P1=J*2*di[0]*I[0]+dj*A0
            R0=2*M[0]*I[0]
            R1=2*(dm[0]*I[0]+M[0]*di[0])
        zz=(-1)**(m+1)*S.rf(n,m+1)*(P1-P0*((n+m+1)*dc+h*trace))+(-1)**m*S.rf(n,m)*(R1-R0*((n+m)*dc+h*trace))
        if extra:zz=s*y*(1-k)*((1-k)*S.diff(zz,K)-h*zz)
        return S.cancel(zz.subs(K,k))
    # d_a3 d_d5 (d_a3+d_L34)(d_a5+d_L45) - d_a3 d_d5 d_a4 d_L35
    # repeated a3 requires multiplicity, term(ids) above assumes distinct.
    t=S.rf(n,4)*J*I[0]**2*I[2]-S.rf(n,3)*(2*M[0]*I[0]*I[2]+M[2]*I[0]**2)
    L34=-h*s*y*(1-k)
    poly=ia**3*t+ia**2*(L34*term([0,2])+edge(1,[0,0])-edge(0,[0,1]))+ia*edge(1,[0],True)
    # d_d5 factor id taken into the measure
    return S.Poly(poly,*vars0).terms()
def srcpoint(xx,yy,ee,kk,ll,W,hh):
    vals=[xx,yy,ee,kk,ll,W/(1+W),1/(1+W)]
    return sum(polycoef(t,hh) *mp.fprod(a**i for a,i in zip(vals,m)) for m,t in terms())
def polycoef(t,b):
    return mp.fsum(int(c)*b**j for (j,),c in S.Poly(t,h).terms())
def angular(z,b,j,m):
    lam=(1-z)/z
    a=4*b-1;d=2*b+1+m;c=4*b-5+j+m
    return lam**(-2-b-m)*(1-z)**c*mp.beta(a,d)*mp.hyp2f1(c,a,a+d,z)
def pref(z,b):
    return (mp.gamma(2*b)/mp.gamma(b))**3*mp.gamma(2*b+1)/(2*z**3*mp.gamma(b)*mp.gamma(4*b-1))
@lru_cache(None)
def function(b):
    D={}
    @lru_cache(None)
    def B(a,c):return mp.beta(a,c)
    for (i,j,m,o,p,r,w),t in terms():
        v=polycoef(t,b)*B(b-2+i,b)*B(2*b-4+j,b-2)*B(2+m,2*b-1)*B(2+o,3*b-3)*B(2+p,2*b)
        D[r,w]=D.get((r,w),0)+v
    return D
def row(z,b):
    return pref(z,b)*mp.fsum(t*angular(z,b,*i) for i,t in function(b).items())
if __name__=='__main__':
    mp.dps=40
    print(len(terms()))
    print(row(mp.mpf('.5'),mp.mpf(3)))
