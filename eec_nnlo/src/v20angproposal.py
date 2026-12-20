"""Independent control variates fixed before held-out runs. No inclusive normalization fit."""
import numpy as np
import ctypes as ct
from v20angcv import root,grid,w,target,json
from functools import lru_cache
import subprocess,os
from v20angbuild import folder,header
lib=folder/('cv.dll' if os.name=='nt' else 'cv.so')
def build():
    folder.mkdir(exist_ok=True,parents=True)
    if not (folder/'exact.h').exists():(folder/'exact.h').write_text(header(),encoding='utf-8')
    src=(root/'src/v20angbulk.cpp').read_text(encoding='utf-8-sig')
    src=src.replace('using R=long double;', 'using R=double;')
    for k in ('exp','pow','cos','sin','log','fabs','sqrt'):src=src.replace(k+'l(',k+'(')
    src=src.replace('static thread_local T num','static T num')
    (folder/'cv.cpp').write_text(src,encoding='utf-8')
    subprocess.run(['g++','-std=c++17','-march=native','-O3','-ffast-math','-shared',('-static' if os.name=='nt' else '-fPIC'),'-Ibuild/v20ang','build/v20ang/cv.cpp','-o',str(lib)],cwd=root,check=True)
@lru_cache(None)
def fast():
    if not lib.exists():build()
    return ct.CDLL(str(lib))
def measure(x,j,z,scale):
    x=np.ascontiguousarray(x,dtype=float)
    out=np.zeros((len(x),19))
    fast().sample(ct.c_int(len(x)),ct.c_int(j),ct.c_void_p(x.ctypes.data),
        ct.c_double(-1 if z=='C' else float(z)),ct.c_double(scale),ct.c_int(0),ct.c_void_p(out.ctypes.data))
    assert np.isfinite(out).all()
    return out[:,:18].reshape((-1,6,3))
def transform(raw,j,scale,powers=(1.3,1.4,1.55,1.55,1.7,1.5)):
    # Finite supports of all shifted events using dominant-anchor replacement.
    v=raw.copy();perm=(6*v[:,0]).astype(int);v[:,0]=6*v[:,0]-perm
    p=np.array(powers)
    g=np.prod(p*v[:,:6]**(p-1),axis=1)
    v[:,:6]**=p
    x,y,s,r,al,be,th,ph,nu=v.T.copy();v[:,0]=(perm+x)/6
    e=np.empty((3,len(v)));i=perm%3;ii=(i+1+perm//3)%3
    k=np.arange(len(v))
    e[i,k]=1;e[ii,k]=x;e[3-i-ii,k]=x*y
    c=np.cos(np.pi*th);d=np.cos(np.pi*ph);p0=np.sin(np.pi*th)*np.sin(np.pi*ph)
    def warp(q,a):return 2*q/(a-(a-1)*q)
    t=warp(al,10);u=warp(be,7)
    for a,X,y0 in [(4,10,al),(5,7,be)]:
        v[:,a]=5*y0/(X+(5-X)*y0)
        g*=5*X/(X+(5-X)*y0)**2
    k0=np.zeros(len(v));k1=k0.copy()
    caps=[]
    def cap(d0,d1):
        return np.sqrt(2)*np.minimum.reduce([e[0]/np.sqrt(d1),e[1]/np.sqrt(d0),e[2]/np.sqrt(d0*d1)])
    for a in (1,scale):
        for b in (1,scale):
            T=a*t;U=u*b;Y=T*U if j else U
            for angle in (-np.ones_like(nu),-np.cos(np.pi*nu),np.ones_like(nu)):
                m=np.sqrt(T*Y)*(c*d+p0*angle)
                x0=T;x1=1+T-2*np.sqrt(T)*c
                if j==0:y0=1+Y+2*np.sqrt(Y)*d;y1=Y;q=x1+Y+2*np.sqrt(Y)*d-2*m
                if j==1:y0=Y;y1=1+Y-2*np.sqrt(Y)*d;q=T+Y-2*m
                if j==2:y0=T+Y+2*m;y1=x1+Y+2*m-2*np.sqrt(Y)*d;q=Y
                valid=(T<2)&(U<2)
                # A necessary condition for nonzero root weights, not the chain condition.
                valid&=x0<2*np.minimum(x1,1)
                if j==0:valid&=y1<2*np.minimum(y0,1)
                if j==1:valid&=y0<2*np.minimum(y1,1)
                if j==2:valid&=2*q/((1+x0+x1)*(1+y0+y1))<.25*np.minimum.reduce([x0/(1+x0+x1),np.minimum(x1,1)/(1+x0+x1),np.minimum.reduce([y0,y1,np.ones_like(T)])/(1+y0+y1)])
                a0=cap(x0,x1);a1=cap(y0,y1)
                k0=np.maximum(k0,valid*a0)
                bound=np.sqrt(2)*np.minimum.reduce([e[1]*e[2]/np.sqrt(x0*y0*q),e[0]*e[2]/np.sqrt(x1*y1*q),e[0]*e[1]/np.sqrt(q)])
                caps.append((valid,a0,a1,bound))
    def energy(cap,v0,W):
        # Inverse transform of old energy E = W q / (W - (W-1)q).
        w=cap*v0
        den=W+(W-1)*w
        return W*w/den,W**2*cap/den**2
    k0=np.minimum(4,k0/e[0]);keep=k0>0
    e3=e[0]*np.where(keep,k0,1)*s
    for valid,a0,a1,bound in caps:
        k1=np.maximum(k1,np.minimum(a1,bound/e3)*valid*(e3<a0))
    W=16 if j==2 else 4
    k1=np.minimum(W,k1/e[int(j==0)])
    keep&=k1>0
    for idx,Z,q0,B in [(2,k0,s,4),(3,k1,r,W)]:
        v[:,idx],w0=energy(np.where(keep,Z,1),q0,B)
        g*=w0
    return v,g*keep,t,u
if __name__=='__main__':
    from v20angbulk import sample
    from time import perf_counter
    build()
    x=grid(6,2475);v,g,t,u=transform(x,1,16)
    for z in ('C','0.50'):
        a=perf_counter();y=measure(v,1,z,16);print('fast',z,perf_counter()-a)
        a=perf_counter();q=sample(v,1,z,16,True)[0];print('slow',perf_counter()-a)
        print(np.max(abs(y-q)/(1+abs(q))),np.max(abs(y-q)*g[:,None,None],axis=(0,1)),flush=True)
