"""Raw-edge Gaussian and independent quadrature checks of the four-leg projection."""
from scipy.special import gamma,hyp2f1
from scipy.integrate import quad
import numpy as np
import json
from v20jetF_check import jac
import v20jetF_ang as L
import v20jetF13 as F
import v20jetF13_orth as O

def raw(D,n,x,b,N):
    # Independent covariance on the original six edges in the order of v20jet4.
    h=1+b
    c=np.array([a-p for i,a in enumerate(np.eye(4))for p in np.eye(4)[i+1:]])
    V=(c/x)@c.T
    M=V.copy()
    weights=1.
    pref=1.
    poles=[i+1 for i,d in enumerate(D) if d<0]
    powers=[i+1 for i,d in enumerate(D) for _ in range(max(d,0))]
    assert len(powers)<=3
    for i in poles:
        p=-D[i-1]
        t,w=jac(N,p,h-p)
        weights=np.multiply.outer(weights,w)
        M=M[...,None,:,:]-t[:,None,None]*np.outer(V[i],V[i])/V[i,i]
        pref*=V[i,i]**(-p)*gamma(h-p)/gamma(h)
    e=n-3*h-sum(D)
    Z=M[...,0,0]
    pref=pref*gamma(h+e)/gamma(h)*Z**e
    def poly(t):
        G=M-t*M[...,0,None,:]*M[...,0,:,None]/Z[...,None,None]
        if not powers:return 1.
        if len(powers)==1:return h*G[...,powers[0],powers[0]]
        if len(powers)==2:
            i,j=powers
            return h*h*G[...,i,i]*G[...,j,j]+h*G[...,i,j]**2
        i,j,k=powers
        return (h**3*G[...,i,i]*G[...,j,j]*G[...,k,k]
                +h*h*(G[...,i,i]*G[...,j,k]**2+G[...,j,j]*G[...,i,k]**2+G[...,k,k]*G[...,i,j]**2)
                +2*h*G[...,i,j]*G[...,j,k]*G[...,k,i])
    a=poly(0)
    d=(poly(1)-poly(-1))/2
    c=(poly(1)+poly(-1))/2-a
    v=(poly(2)-a-2*d-4*c)/6 if len(powers)==3 else 0.
    y=a-e*(d-v)/h+e*(e-1)*c/(h*(h+1))-e*(e-1)*(e-2)*v/(h*(h+1)*(h+2))
    return np.sum(weights*pref*y)

def projected(D,n,x,b,N):
    if min(D[:4])>=0:
        u=x[0]+x[1]
        z=(*x,u,1-u)
        ans=sum(float(v[0])*np.prod(np.power(z,K)) for K,v in O.angle(n,D).items())
        return (ans*gamma(1-2*b)/gamma(1+b)/b**2
                *(1/x[0]+1/x[1])**(n-3-3*b-sum(D))*(1/x[2]+1/x[3])**D[-1])
    x,D=F.oriented((),x,D)
    q=x[0]+x[2]
    r=x[1]+x[3]
    A=r*x[2]/x[0]
    B=q*x[3]/x[1]
    t,w=jac(N,b,1.)
    E=(1+A+B)**(-3*b)
    U=np.sum(w*(1+A+B*t)**(-3*b))
    V=np.sum(w*(1+A*t+B)**(-3*b))
    W=np.sum(w[:,None]*w*(1+A*t[:,None]+B*t)**(-3*b))
    ans=0.
    for (g,a,c,u,v,k,j,l),e in F.angular(n,D).items():
        ans+=float(e[0])*(E,U,V,W)[g]*A**a*B**c*(1+A)**u*(1+B)**v*(1+A+B)**k*q**j*r**l
    return ans*gamma(1-2*b)/gamma(1+b)*(q*r)**(3+3*b-n)*(A+r)**(2*D[0])*(B+q)**(2*D[3])/b**2

def run():
    from v20jetF13_af import source
    items={(n,d) for (n,j),extra,l,x,d,c in F.groups()}
    items.update((n,d) for (n,j),extra,l,x,d,c in source())
    tests=[]
    tests_w=[]
    saved=[(m,m.b,m.h)for m in (F,L,O)]
    seed=L.seed
    def clear():
        for f in (F.angular,F.wfactor,L.beta_powers,L.both,L.leg,O.angle):f.cache_clear()
    try:
        for num,den in ((9,8),(21,16)):
            b=num/den
            for m in (F,L,O):
                m.b=F.S([F.Q(num,den)])
                m.h=1+m.b
            L.seed={(0,0,0,0,0,0):F.b**2}
            clear()
            for x in ((.21,.34,.31,.14),(.43,.14,.08,.35)):
                for n,D in sorted(items):
                    p=raw(D,n,np.array(x),b,42)
                    u=projected(D,n,x,b,42)
                    tests.append(dict(n=n,D=D,x=x,b=b,reference=p,candidate=u,
                                      scaled=float(abs(u-p)/(1+abs(p)))))
            for z in (.16,.31,.58):
                T=hyp2f1(8*b,1,1+6*b,1-z)/6
                for m in range(-1,4):
                    p=quad(lambda t:b*t**(3+6*b-m)/(z+(1-z)*t)**(5+8*b),0,1,epsrel=1.e-13)[0]
                    u=sum(float(a[0])*z**i*(1-z)**j*T**c for (c,i,j),a in F.wfactor(m).items())
                    tests_w.append(dict(z=z,m=m,b=b,reference=p,candidate=u,scaled=abs(u-p)/(1+abs(p))))
    finally:
        for m,b,h in saved:m.b,m.h=b,h
        L.seed=seed
        clear()
    return dict(gaussian=tests,schwinger=tests_w)

if __name__=='__main__':
    T=run()
    for case,V in T.items():
        print(case,len(V),max(v['scaled']for v in V))
        print(max(V,key=lambda w:w['scaled']))
        assert max(v['scaled']for v in V)<2.e-10
    (F.results/'v20jetF13_check.json').write_text(json.dumps(T,indent=1)+'\n',encoding='utf8')
