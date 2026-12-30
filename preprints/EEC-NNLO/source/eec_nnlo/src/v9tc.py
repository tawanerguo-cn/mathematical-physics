"""Analytic endpoint expansion and two finite integrations for all triple splittings."""
from v9factor import read,json,root,log
from scipy.special import roots_legendre
import numpy as np
from math import factorial
from mpmath import mp
from functools import lru_cache
R=np.longdouble
def mul(a,b):
    return np.array([sum(a[j]*b[i-j] for j in range(i+1)) for i in range(5)])
def exp(x):
    return np.array([x**i/factorial(i) for i in range(5)])
def angular(t,u,D):
    # r for common leg with fractions z,y,x, respectively
    v=u*D/((1+u)*(1+t*u))
    y=u/((1+u)*(1+t))
    x=t*t*u/((1+t*u)*(1+t))
    def series(r,N):
        q=np.array([1.,0.,0.,0.,0.],dtype=R)
        a=np.zeros((5,*D.shape),dtype=R)
        p=np.ones_like(D)
        for n in range(N):
            a+=p*q[:,None,None]
            p=p*r
            for i in range(1,5):q[i]+=q[i-1]*(-1)/(n+1)
        return a
    # -b v/(1-b) F(1,1;2-b;v) = -b sum n!/(1-b)_(n+1) v^(n+1)
    def near(v,N):
        q=np.array([1.,0.,0.,0.,0.],dtype=R)
        a=np.zeros((5,*D.shape),dtype=R)
        p=np.ones_like(D)
        for n in range(1,N+1):
            for i in range(1,5):q[i]+=q[i-1]/n
            p=p*v
            a[1:]-=p*q[:4,None,None]/n
        return a
    pi=R(str(mp.pi))
    g=mul([1,0,pi*pi/6,0,7*pi**4/360],exp(np.log(D)))
    return [near(v,158),series(y,78)*(1-y),series(x,44)*(1-x),exp(D*0)],g
def rational(pair,t,u):
    def poly(v):
        w=read(v)
        d=w.degrees() if w else [0]*11
        a=np.zeros((5,d[5]+1,d[6]+1),dtype=R)
        for k,c in w.terms():
            if k[10]<5:a[k[10],k[5],k[6]]=R(int(c.p))/int(c.q)
        return np.array([np.polynomial.polynomial.polyval2d(t,u,z) for z in a])
    p,d=map(poly,pair)
    for i in range(5):
        for j in range(i):p[i]-=p[j]*d[i-j]
        p[i]/=d[0]
    return p
def inner(A,r,s,w):
    # returns b^2 times the subtracted two dimensional integral
    L=np.log(s)
    P=exp(2*L);Q=exp(r*L)
    A0=A[:,0,0]
    b=A0/(2*r)
    for v,p,f in [(A[:,0,1:],Q,2),(A[:,1:,0],P,r)]:
        q=mul(v-A0[:,None],p)
        b[1:]+=q[:4]@w/f
    v=A[:,1:,1:]-A[:,0:1,1:]-A[:,1:,0:1]+A0[:,None,None]
    q=mul(mul(v,P[:,:,None]),Q[:,None,:])
    b[2:]+=(q[:3]@w)@w
    return b
def weights(n):
    # b * integral x^(-1+b) times shifted Legendre basis. Newton iteration in extended precision.
    p=roots_legendre(n)[0].astype(R)
    for step in range(3):
        v=np.polynomial.legendre.legvander(p,n)
        g=n*(v[:,n-1]-p*v[:,n])/(1-p*p)
        p=p-v[:,n]/g
    w=1/((1-p*p)*g*g)
    c=np.array([1,0,0,0,0],dtype=R)
    out=c[:,None]*w
    for i in range(1,n):
        c=mul(c,[-1,*[2*(-1)**(k-1)/R(i)**k for k in range(1,5)]])
        out+=(2*i+1)*c[:,None]*w*v[:,i]
    return (1+p)/2,out
def spectral(A,r,w):
    a=w*np.array([R(2)**(i-1) for i in range(5)])[:,None]
    b=w*np.array([R(r)**(i-1) for i in range(5)])[:,None]
    return mul(mul(A,b).sum(axis=2),a).sum(axis=1)
def run(n,exact=True):
    mp.dps=45
    p,w=roots_legendre(n)
    p=(p.astype(R)+1)/2
    s=p**3
    w=R(1.5)*w/p
    t,u=np.meshgrid(np.r_[R(0),s],np.r_[R(0),s],indexing='ij')
    if exact:
        s,w=weights(n)
        t,u=np.meshgrid(s,s,indexing='ij')
    D=1+t+t*u
    G,g=angular(t,u,D)
    out={}
    raw=json.loads((root/'results/v9ordered.json').read_text())
    # 6/2 times c^2 B(h,2h)/Dir(h,h,h) = 3 exp(-2gamma b)/Gamma(2h)
    coef=np.array([R(str(z)) for z in mp.taylor(lambda b:3*mp.exp(-2*mp.euler*b)/mp.gamma(2+2*b),0,4)])
    E=exp(-3*np.log(D))
    for key,items in raw.items():
        f=[rational(pair,t,u) for pair in items]
        a=sum(mul(k,v) for k,v in zip(f,G))
        b=mul(f[0],g)
        if exact:val=spectral(mul(a,E),1,w)+spectral(mul(b,E),2,w)
        else:val=inner(mul(a,E),1,s,w)+inner(mul(b,E),2,s,w)
        out[key]=mul(coef,val)*[1,-1,1,-1,1]
    return out
if __name__=='__main__':
    v=run(36);w=run(54);alt=run(88,False);out={}
    for key,q in w.items():
        err=max(abs(q-v[key])/(1+abs(q)))
        delta=max(abs(q-alt[key])/(1+abs(q)))
        log(key,q,err,delta)
        assert err<1.e-10 and delta<1.e-6
        out[key]=dict(low=v[key].astype(float).tolist(),high=q.astype(float).tolist(),scaled_change=float(err),direct_change=float(delta),direct=alt[key].astype(float).tolist())
    (root/'results/v9tc.json').write_text(json.dumps(out,indent=1)+'\n')
