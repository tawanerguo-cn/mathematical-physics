"""No EERAD3 executable needed. Integrated D4 subtraction terms in the rho prescription."""
from functools import lru_cache
import numpy as np
from scipy.special import roots_legendre,spence
from mpmath import mp
from math import pi
log=np.log

@lru_cache(None)
def sd():
    with mp.workdps(46):
        # coefficients of I(x,y) and d_y I(x,y) evaluated at x=y=rho.
        g=mp.gamma;d=mp.digamma
        parts=[(2,0,0,2),(1,0,2,2),(1,0,3,1),(1,2,0,2),(mp.mpf('2.5'),1,1,1),(mp.mpf('.5'),1,2,1)]
        def f(t):
            V=D=mp.mpc(0)
            for k,i,j,n in parts:
                a=k*g(t+i)*g(t+j)*g(n)/g(2*t+i+j+n)
                V+=a
                D+=a*(d(t+j)-d(2*t+i+j+n))
            return V,D
        N=22
        vals=[mp.expjpi(mp.mpf(2)*j/N)/40 for j in range(N)]
        tab=[f(x) for x in vals]
        return tuple(np.array([float(mp.re(sum(v[i]/x**k for v,x in zip(tab,vals)))/N) for k in range(-3,1)]) for i in range(2))
def grid(n):
    t,w=roots_legendre(n)
    x=(1+t)/2;y=(1-t)/2
    # cubic smoothstep at both edges
    return (x*x*(1+2*y),y*y*(1+2*x),3*x*y*w)
@lru_cache(None)
def e31(n):
    # e30=2/3 (1-w)^3+(1-w)^2 w, E= int w^(rho-1) e30 dw
    E=np.array([0,0,2/3,-8/9])
    t,tc,wt=grid(n)
    t=t[None,:];tc=tc[None,:]
    w,wc,dw=grid(n)
    w=w[:,None];wc=wc[:,None]
    u=t*wc;v=tc*wc
    a=log(t*tc)+13/6
    b=spence(t)+spence(tc)+1.5*log(t*tc)-40/9
    R=lambda s:spence(s)+spence(w)+log(s)*log(w)-pi*pi/6
    q=t*t+tc*tc
    d=wc**3*q+wc**2*w
    value=-(R(u)+R(v)+1.5*log(u*v)+13/6*log(w)-40/9)*d+(R(u)*u+R(v)*v)*w*wc
    rem=(value+(a*log(w)+b)*q)/w
    F=np.array([0,0.,float(-(b*q)@wt @np.ones(1)),float(dw@rem@wt)])
    return E,F
def project(z,n=100):
    sd0,sd1=sd()
    E,F=e31(n)
    out=np.zeros((2,4))
    t,tc,wt=grid(n)
    v=tc/(1-z*t)
    s=z*t*v
    u=t*(1-z)/(1-z*t)
    J=(t*v)**2/(2*(1-z*t))*wt
    for a,b,c in [(s,u,tc),(u,s,tc),(u,tc,s)]:
        T=(b*b+c*c+2*a)/(b*c)
        V=(a/(a+b)+a/(a+c)+(a+c)/b+(a+b)/c)/2
        for x,y in [(b,c),(c,b)]:
            V+=log(x)*(x/(a+y)+(.5*(4*a*a+2*a*x+4*a*y+x*y))/(a+y)**2)
        V-=T*(spence(b)+spence(c)+log(b)*log(c)-pi*pi/6+5/3*log(b*c))
        for W in (b,c):
            L=log(W)
            D=(((-7+2*L)/3*T)[:,None]*sd0+(2/3*T)[:,None]*sd1)
            Q=(.5*(V+(5.5-11/6*L)*T)[:,None]*E+.5*T[:,None]*F-T[:,None]/6*np.array([0,0,1,-1]))
            for i,B in enumerate((D,Q)):
                k=(2-i)*L
                for p in range(4):
                    out[i,p]+=J@sum(B[:,p-j]*k**j/h for j,h in enumerate((1,1,2,6)[:p+1]))/4
    return out
if __name__=='__main__':
    print('SD',sd())
    for n in (40,80,160,320,640):
        print(n,e31(n),project(.5,n))
