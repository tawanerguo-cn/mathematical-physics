"""Universal two-dimensional shape moment after soft-energy order and dy integration."""
from functools import lru_cache
from mpmath import mp
from scipy.special import spence
import numpy as np
from v20np5fa_halfline import reduced
from v20np5fa_kernels import save,load

@lru_cache(None)
def coefficients(n=15):
    # h*coth(h)-1, J/I, J/p, R/(hI), R/(hp) for |h|<=.375.
    result=[[0.],[2*np.log(2.)],[0.],[2*np.log(2.)],[0.]]
    with mp.workdps(50):
        for j in range(1,n+1):
            t=2*j
            b=mp.bernoulli(t)*2**t/mp.factorial(t)
            l=b*(2**t-1)/t
            for row,u in zip(result,[b,2*l/(t+1),-4*(t-1)*l/(t+1),
                                     4*l/((t+1)*(t+2)),-8*t*l/((t+1)*(t+2))]):
                row.append(float(u))
    return tuple(map(np.asarray,result))

def cubelog(x):
    # Li_3(-x), 0 <= x < exp(-.75).
    v=np.zeros_like(x)
    for j in range(46,0,-1):v=(-x)*(v+1./j**3)
    return v

def values(x,ell,second=False,cap=False):
    a=np.log(x)
    g=np.log1p(x)-np.pi**2/6*x/(1+x)**2
    if second:
        p=1/x
        shift=a
        a=0.
        Cx=(x-3-np.exp(ell))/(1+np.exp(ell))
    else:
        p=x
        shift=0.
        Cx=(-3*x-np.expm1(ell))/(x+np.exp(ell))
    h=(ell-a)/2
    k=abs(h)
    k,p,Cx=np.broadcast_arrays(k,p,Cx)
    small=k<=.375
    I,J,R=[np.empty_like(k)for _ in range(3)]
    if small.any():
        t=k[small]
        b,l,m,u,v=(np.polynomial.polynomial.polyval(t*t,row)for row in coefficients())
        I[small]=s=4*(Cx[small]*(1+b)+p[small]*b)
        J[small]=l*s+m*p[small]
        R[small]=t*(u*s+v*p[small])
    if (~small).any():
        q=~small
        t=k[q];r=p[q]
        f=t/np.tanh(t)-1
        I[q]=s=4*(Cx[q]*(1+f)+r*f)
        e=np.exp(-2*t)
        Li=spence(1+e)
        H=(Li+np.pi**2/12)/t
        W=np.pi**2/6+t*t/6-(cubelog(e)+.75*1.2020569031595942854)/t
        J[q]=(t+H)*s+4*r*(H-np.log(2)-np.log1p(e))
        R[q]=(t*t/2+W)*s+4*r*(W-t*H-t*t/2)
    if cap:
        # U(-h) = I/2 - (I/2)*log(cosh h)/h + p*(tanh h - 2 log(cosh h)/h).
        # tanh h - 2 log(cosh h)/h starts at h^3, which matters for p=1/x.
        U=I/2
        if small.any():
            t=h[small]
            c=np.arange(1,len(coefficients()[0]))
            d=coefficients()[0][1:]*(4.**c-1)/(2*c)
            P=lambda v:np.polynomial.polynomial.polyval(t*t,v)
            U[small]+=t*(-I[small]*P(d)/2+p[small]*P((2*c-2)*d))
        if (~small).any():
            t=h[~small]
            v=(abs(t)+np.log1p(np.exp(-2*abs(t)))-np.log(2))/t
            U[~small]+=p[~small]*(np.tanh(t)-2*v)-I[~small]*v/2
        return g*I-ell*U,np.zeros_like(U)
    B=(g-(a+ell)/2)*I-4*ell*g+2*ell*ell+4*a*ell
    T=-2*R+2*(np.maximum(a,ell)-g)*J+((a-2*g)*h-g*(g-ell))*I
    V=8*ell**3/3-2*a*ell**2+4*ell*(a*a+g*g-a*g-g*ell)+4*np.maximum(0,a-ell)**3/3
    return B,T+V+shift*B

def project(n,cap=False):
    u,w=np.polynomial.legendre.leggauss(n)
    u=(1+u)*.5;w=w*.5
    t=u[:,None];v=u[None,:]
    z=w[:,None];b=w[None,:]
    parts=[]
    for side in (0,1):
        if side:
            m=t*t/(t*t+(1-t)**3)
            r=.5+.5*m
            jac=z*(2/t+3/(1-t))*m*(1-m)/r
        else:
            r=.5*t**4
            jac=z*8/t
        x=r*r
        high=np.arccos(r/2)
        if side:
            low=np.arccos(.5/r)
            intervals=[(0.,low),(low,high),(high,np.pi)]
        else:
            intervals=[(0.,high),(high,np.pi)]
        for j,(lo,hi)in enumerate(intervals):
            if j==0:
                angle=hi*v**3;weight=b*hi*3*v**2
            else:
                angle=lo+(hi-lo)*v;weight=b*(hi-lo)
            ell=np.where(r<.3,np.log1p(np.where(r<.3,x-2*r*np.cos(angle),0.)),
                         np.log((1-r)**2+4*r*np.sin(angle/2)**2))
            a,c=values(x,ell,cap=cap)
            d,e=values(x,ell,True,cap=cap)
            parts.append([float(np.sum(jac*weight*p/np.pi))for p in (a+d,c+e)])
    return np.array(parts)

def check():
    samples=[('.36','1.82'),('.36','.71'),('.64','.21'),('.49','.49'),('.25','1'),
             ('1e-10','1.0000120001'),('1e-16','.9999999800000001'),('.999','1.2e-6')]
    err=0.
    with mp.workdps(65):
        for x,L in samples:
            a=mp.mpf(x);l=mp.log(mp.mpf(L))
            for kind in (False,True):
                ref=np.array(reduced(a,l,kind),float)
                direct=np.array(values(np.array([float(a)]),np.array([float(l)]),kind)).reshape(-1)
                err=max(err,max(abs(ref-direct)/(1+abs(ref))))
    return float(err)
def run():
    err=check()
    j=float(load('halfline')['one_order_single_pole'])
    print('shape integrand',err,'J target',j,flush=True)
    assert err<1e-11
    rows=[]
    for n in (20,32,48,64,84,105):
        p=project(n)
        s=p.sum(0)
        print(n,s.tolist(),s[0]-j,flush=True)
        tri=float(project(n,True).sum(0)[0])
        rows.append(dict(n=n,panels=p.tolist(),sum=s.tolist(),pole_difference=float(s[0]-j),triple_soft=tri))
    assert abs(s[0]-j)<1e-8
    save('charted',dict(rows=rows,pointwise_error=err,target=j,
         warning='A single energy ordering before multiplication by the hard tree. The ladder is numerical, not a bound.'))
if __name__=='__main__':run()
