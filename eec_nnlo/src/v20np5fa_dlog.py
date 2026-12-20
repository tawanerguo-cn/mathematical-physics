"""Integrate the double energy endpoint for the physical projective radial map."""
from functools import lru_cache
import numpy as np
from scipy.special import spence
from v20np5fa_joint import K12,nodes
from v20np5fa_kernels import save,load
def key(c):
    m,n,k,i,j,t,h,en,s,ref,f,r,u,v,w=map(int,c)
    def pair(i,side):
        a=(i+(1 if side else -1))%5
        b=(2*i-a)%5
        return a,1 if a==k else 2 if b==k else 0
    if not t:
        l,a=pair(i,h&1);q,b=pair(j,h&2)
        dx=l in ((j+1)%5,(j+4)%5)
        dy=q in ((i+1)%5,(i+4)%5)
    else:
        a=b=1 if k==(i+4)%5 else 2 if k==(j+1)%5 else 0
        dx=t<4;dy=True
    return t,s,a,b,dx,dy,v,w
def single(a,b,k):
    m=np.abs(a)**2;n=np.abs(b)**2
    r=m*(2 if k==1 else 1);s=n*(2 if k==2 else 1)
    P=.5*(r+s+np.sqrt((r-s)**2+4*m*n))
    h=np.conj(a)*b/P if k else 0.
    return np.log(P/2),h
def moments(x,y,f,k):
    t,s,a,b=k[:4]
    if not t:
        z=np.sqrt(x*y if s==1 else x)
        w=np.sqrt(x*y if s==2 else y)
        A=single(1,z,a);B=single(1,w,b)
    else:
        z=np.sqrt(x)*f;r=np.sqrt(y)
        if t==1:A=single(1,z*r,a);B=single(1,(1+z)*r,b)
        elif t==2:A=single(1,z,a);B=single(r,1+z*r,b)
        elif t==3:A=single(r,1,a);B=single(z*r,1+z,b)
        elif t==4:A=single(1,r,a);B=single(1,(1+z)*r,b)
        else:A=single(r,1,a);B=single(r,1+z,b)
    U=-2*(A[0]+B[0])
    D=spence(1-np.abs(A[1])**2)+spence(1-np.abs(B[1])**2)
    if t and a:D+=2*spence(1-A[1]*np.conj(B[1])).real
    return U,U*U+8*D


@lru_cache(None)
def correction(k,n):
    t,s,a,b,dx,dy,u,v=k
    l,g=nodes(n)
    r=l**3/(l**3+(1-l)**2)
    h=g*(1-r)*(3/l+2/(1-l))
    x=r[:,None,None];y=r[None,:,None]
    f=np.exp(1j*np.pi*(1-l**2))[None,None,:] if t else 1.
    hp=(2*l*g)[None,None,:] if t else 1.
    hx=h[:,None,None];hy=h[None,:,None]
    X=moments(x,y,f,k)
    Y=moments(x,0.,f,k)
    Z=moments(0.,y,f,k)
    W=moments(0.,0.,f,k)
    D,E=(X[j]-Y[j]-Z[j]+W[j]for j in range(2))
    P=hx*hy*hp
    T=np.sum(P*D)
    H=np.sum(P*((u*np.log(x)+v*np.log(y))*D+E/2))
    def weight(x):return np.log1p(x)-np.pi**2/6*x/(1+x)**2
    if dx:
        d=weight(y)
        T+=np.sum(hy*hp*d*Z[0])
        H+=np.sum(hy*hp*d*((v*np.log(y)-u*d/2)*Z[0]+Z[1]/2))
    if dy:
        d=weight(x)
        if t in (3,5):d=d-np.log(np.abs(1+np.sqrt(x)*f)**2)
        T+=np.sum(hx*hp*d*Y[0])
        H+=np.sum(hx*hp*d*((u*np.log(x)-v*d/2)*Y[0]+Y[1]/2))
    return float(T),float(H)
def run(z,n):
    import time
    start=time.monotonic()
    f=K12(z,change=lambda c:correction(key(c),n))
    print('double soft',z,n,f,'elapsed',time.monotonic()-start,flush=True)
    save('dlog_%s_%d'%(z,n),dict(z=z,n=n,series=f.tolist()))
    return f
if __name__=='__main__':
    import sys
    for m in (sys.argv[1:]or [20,32,48]):
        for z in [.25,.5,.75]:run(z,int(m))

