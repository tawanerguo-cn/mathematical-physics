"""Azimuthal conditional expectation on the untransformed sphere, then
three-dimensional Gauss check on A,B energies and u. No GPL input.
"""
import numpy as np
from scipy.special import spence,roots_legendre
from singlet_born import numerator,Gs
from pathlib import Path
import time,sys,json
ROOT=Path(__file__).resolve().parents[1]
def pair(z,k,t,u):
    X=(1-k)/(1-z*k)
    q=z*k*X;x=t*X;y=t*k;g=t*t*q;m=(1-t)*(1-t*q)
    A=x-g;B=y-g;Z=m*g/(A*B)
    y0=1-Z
    v=u+Z-2*u*Z
    W2=4*u*(1-u)*Z*(1-Z)*B*B
    H=g+A*u+B*v;K=g+A*(1-u)+B*(1-v)
    def radius(u):
        # positive Bernstein form of H^2-W^2 based on its endpoint values
        h=g+B*Z
        e=x+y-h
        # Difference of squares can be small near the internal minimum.
        # Use the product of H+-w with H-w from the collinear distance.
        vmin=(np.sqrt(u*(1-Z))-np.sqrt((1-u)*Z))**2
        vmax=(np.sqrt(u*(1-Z))+np.sqrt((1-u)*Z))**2
        return np.sqrt((g+A*u+B*vmin)*(g+A*u+B*vmax))
    zH=radius(u);zK=radius(1-u)
    dH=W2/(zH*H*(H+zH));dK=W2/(zK*K*(K+zK))
    def R(u):
        a=A*u;b=-g-a
        return (numerator(g,a,A-a,b,B-b,m)/(A+m)-numerator(g,b,B-b,a,A-a,m)/(B+m))/(g*m)
    same=Gs(g,A*u,A*(1-u),B*v,B*(1-v),m)+R(u)*dH-R(1-u)*dK
    a=A*u;b=g;c=A*(1-u);e=m
    def N(d):
        f=B-d;h=g+a+d;w=x+y-h
        return (numerator(a,b,c,d,e,f)-numerator(a,d,e,b,c,f)*w/(B+m)
               -numerator(a,c,b,e,d,f)*h/(A+m)
               +numerator(a,e,d,c,b,f)*h*w/((A+m)*(B+m)))/a
    s1=(a+1)*(c*c+B*B+g*g+m*m)/(u*(A+m)*(B+m)*(a-x)*(a+y))
    s2=N(-g-a)/((B+g+a)*(x+y))
    s3=N(x+y-a-g)/((a-x)*(x+y))
    cross=(Gs(a,b,c,B*v,e,B*(1-v))+s1*(np.sign(u-y0)-(u-y0)/(1-v))+s2*dH+s3*dK)
    # Symmetries already used in the integrals, not valid pointwise for arbitrary test weights.
    la=np.log(A/m);lb=np.log(B/m)
    J=t*(1-q)*(x*y)**2/(2*(1-z*k))
    Sv=J/2*same*(la*np.log(u)-spence(u))
    Cv=J/4*cross*(la*lb+(la+lb)*np.log(Z)-spence(Z)-2*la*np.log1p(-u)+2*spence(1-u))
    return Sv,Cv
def direct(z,n):
    r,w=roots_legendre(n);r=(r+1)/2;w=w/2
    v=np.sin(r*np.pi/2)**2
    p=w*np.sin(np.pi*r)*np.pi/2
    t=(1-r[:,None]**2)
    k=v[None,:]
    X=(1-k)/(1-z*k);q=z*X*k
    x=t*X;y=t*k;g=q*t*t
    Z=z*(1-t)*(1-t*q)/((1-z*x)*(1-z*y))
    H=(2*r*w)[:,None]*p[None,:]
    out=np.zeros(2)
    # The angular discontinuity is exactly at u=1-Z.
    for s,Q in zip(v,p):
        for u,scale in ((s*(1-Z),1-Z),(1-s*Z,Z)):
            val=pair(z,k,t,u)
            out+=np.array([(M*(H*scale)).sum()for M in val])*Q
    assert np.isfinite(out).all()
    return out
if __name__=='__main__':
    out=[]
    for z in [.5,.37]:
        for n in [16,24,40,64,92]:
            s=time.perf_counter()
            v=direct(z,n)
            print(z,n,v,time.perf_counter()-s,flush=True)
            out.append(dict(z=z,n=n,values=v.tolist()))
    (ROOT/'results/v20sing_gdirect.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf-8')
