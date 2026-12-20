"""K and v circle charts for the regulated, quark-pair measurement in FFA."""
from pathlib import Path
from functools import lru_cache
from scipy.special import roots_legendre
import ctypes as ct
import numpy as np
import subprocess,json,time
ROOT=Path(__file__).resolve().parents[1]
@lru_cache(None)
def lib(long=False):
    folder=ROOT/'build/v20mixsphere'
    folder.mkdir(parents=True,exist_ok=True)
    exe=folder/('angL.dll'if long else 'angD.dll')
    src=ROOT/'src/v20mixsphere.cpp'
    files=[src,src.with_name('v20mixspin.hpp'),src.with_name('v20purespin.hpp')]
    if not exe.exists() or any(x.stat().st_mtime>exe.stat().st_mtime for x in files):
        subprocess.run(['g++','-O3','-std=c++17','-march=native','-mstackrealign','-fno-math-errno','-fno-tree-vectorize',
                        '-fno-trapping-math',str(src),'-shared','-static-libgcc','-static-libstdc++',
                        '-o',str(exe)]+(['-DEXTENDED']if long else []),cwd=folder,check=True)
    dll=ct.CDLL(str(exe));I=ct.c_int
    fp=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
    dll.integrate.argtypes=[I,I,fp,fp,fp,I];dll.integrate.restype=None
    dll.moments.argtypes=[I,I,fp,fp,fp,fp,I,I];dll.moments.restype=None
    dll.angular.argtypes=[I,fp,fp,fp,I];dll.angular.restype=None
    return dll
def arg(z,Z,u,p=.5):
    U=np.array(u,dtype=float);M=(1-Z)/(1-z)
    assert 0<Z<z<1 and U.shape==(3,) and min(U)>0 and abs(U.sum()-1)<1.e-14 and 0<p<1
    if np.min(np.abs(np.r_[U-Z,1-U-Z]))<2.e-14:
        raise ValueError('a v circle is tangent, or two different circles intersect')
    return np.r_[Z,np.expm1(p*np.log(M)),np.expm1((1-p)*np.log(M)),U]
def local(a,data,long=False,pure=False):
    x=np.ascontiguousarray(data,dtype=np.float64).reshape(-1,4)
    y=np.zeros((len(x),2))
    lib(long).angular(len(x),a,x,y,int(pure))
    return y
@lru_cache(None)
def legendre(n):
    x,w=roots_legendre(n)
    return np.c_[1+x,w]/2
def integral(a,n=18,m=32,method=1,long=False,pure=False):
    """Four rows v0, v1, v2, K12. Columns pole, logarithmic edge, finite bulk."""
    result=np.zeros((4,4))
    lib(long).integrate(n,m,a,legendre(n),result,method+4*int(pure))
    if not np.isfinite(result).all():raise ArithmeticError(a)
    return result[:,:3]
@lru_cache(None)
def mellin(n,alpha,beta):
    x,w=legendre(n).astype(np.longdouble).T
    V=np.polynomial.legendre.legvander(2*x-1,n-1)
    c=np.zeros((n,5),dtype=np.longdouble)
    c[0,0]=1/beta
    for i in range(1,n):
        c[i,0]=-c[i-1,0]
        for j in range(1,5):
            c[i,j]=-c[i-1,j]+alpha*(c[i-1,j-1]-c[i,j-1])/i
    return np.asarray((w[:,None]*V*(1+2*np.arange(n)))@c,dtype=np.float64)
@lru_cache(None)
def anchored(n,alpha,beta):
    """Mellin interpolation of the first divided difference with the pole held fixed."""
    x,w=legendre(n).astype(np.longdouble).T
    V=np.polynomial.legendre.legvander(2*x-1,n-1)
    c=np.zeros((n,4),dtype=np.longdouble)
    c[0]=(-np.longdouble(alpha))**np.arange(4)
    for i in range(1,n):
        c[i,0]=0
        for j in range(1,4):
            c[i,j]=((1-i)*c[i-1,j]+alpha*(c[i-1,j-1]-c[i,j-1]))/(1+i)
    out=np.zeros((n+1,5))
    out[1:,1:]=(alpha/beta*w[:,None]/x[:,None]*V*(1+2*np.arange(n)))@c
    out[0,0]=1/beta
    out[0,1:]=-out[1:,1:].sum(0)
    return out
def moments(a,n=18,m=32,method=1,long=False,pure=False,mult=None,edge=True):
    """Independent radial projection. Four rows; columns nu^-1 .. nu^3."""
    mult=max(1,n//6) if mult is None else mult
    centered=method&1
    W=np.empty((4,n+int(edge),5))
    for h in range(4):
        beta=1 if pure or h in (0,3)else .5
        W[h]=(anchored if edge else mellin)(n,beta if centered and (h==3 or method&16) else 2*beta,beta)
    if pure and a[0]<min(a[3:]):
        x,w=legendre(n).T
        W[3]=0;W[3,int(edge):,1]=w if centered else 2*x*w
    r=np.zeros((4,5))
    grid=np.vstack(([0.,0.],legendre(n))) if edge else legendre(n)
    lib(long).moments(len(grid),m,a,grid,W,r,method+4*int(pure),mult)
    assert np.isfinite(r).all()
    return r
def evaluate(z,Z,u,p=.5,**kw):
    a=arg(z,Z,u,p)
    t=np.log((1-Z)/(1-z))
    h=z*np.exp(t)
    r=integral(a,**kw)*t/(2*z**2*(1-z)*h**3)
    return np.array([r[:,0].sum(),r[:,1:].sum()])
def examples():
    return [(0.5,1/201,[1/3]*3),(.5,.05,[.20,.36,.44]),
            (.5,.29,[.07,.42,.51]),(.75,.5,[.3,.34,.36]),(.75,.67,[.22,.41,.37])]
if __name__=='__main__':
    import sys
    for z,Z,u in examples():
        a=arg(z,Z,u)
        for n in (map(int,sys.argv[1:]) if len(sys.argv)>1 else [5,9,13,17,24]):
            start=time.perf_counter()
            y=integral(a,n,2*n)
            print(z,Z,n,round(time.perf_counter()-start,3),y.sum(0),flush=True)
