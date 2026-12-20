"""Physical radial Gaussian and angular monomials at exact positive points."""
from v20endFAprobe import probe
from v20endFApoleang import *
idx,_=probe(0)
R0=raw(660,4,0)
for x,y,a,c,t,s in ((1,2,3,4,5,6),(3,1,2,4,5,1)):
    F=[Q(p.subs(dict(x=x,y=y,r=a,s=c,u=t,v=s)).leading_coefficient())for p in alphabet(0)]
    H=Q(1,10)
    f0=sum(sum(z*H**j for j,z in enumerate(q.coeffs()))*prod(u**l for u,l in zip(F,d)) for (g,d),q in R0.items())
    x,y,a,c,t,s=map(Q,(x,y,a,c,t,s))
    X=x
    P=1+X
    R=P*y*(1+c)
    r=R*t/(c+(1+c)*t)
    a0=x/(1+a*(1+t))
    z=t/(1+t)
    p=X-a0
    S=p+P*s
    T=1+X+P*s+R
    g=1+a0+r
    J=X*P**2*(1+c)/(t*(1+a*(1+t))**2)
    u=X/(1+a)
    v=P*y
    A=1/v+1/u
    V=A*(1+1/u)-1/u**2
    D=(1/u/A)**2
    E=(1-1/u/A)**2
    f=J*a0**2*R**2*T**(-5)*(r/R)**2/(S-p)/(g+S)*(g+p)*z/(a0*R*(X*r)**2)*2*H*(1-2*H)*A/V**2*(a0*D+R*E+a0*R+(a0+R)*(1+H)*V/A**2/(1-2*H))
    print('ratio',f0/f)
    assert f0==f
