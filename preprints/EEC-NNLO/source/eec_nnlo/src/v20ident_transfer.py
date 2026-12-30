"""Exact recoil corrections for identical interference at fixed EEC angle."""
from pathlib import Path
from functools import lru_cache
import ctypes as ct
import subprocess,os
import numpy as np
from mpmath import mp
root=Path(__file__).resolve().parents[1]
area=root/'build/v20ident'
libpath=area/('v20ident_transfer'+('.dll' if os.name=='nt' else '.so'))
A=np.array([1.,-.5,0.])
def build():
    area.mkdir(parents=True,exist_ok=True)
    subprocess.run(['g++','-O3','-std=c++17','-fno-math-errno','-shared','-mstackrealign',
                    '-static' if os.name=='nt'else'-fPIC',
                    'src/v20ident_transfer.cpp','-o',str(libpath)],cwd=root,check=True)
@lru_cache(None)
def kernel():
    if not libpath.exists() or libpath.stat().st_mtime<(root/'src/v20ident_transfer.cpp').stat().st_mtime:build()
    lib=ct.CDLL(str(libpath))
    lib.ident_transfer.restype=None
    lib.ident_log.restype=None
    return lib
def moments(z,n,power=3):
    a=np.empty(4)
    kernel().ident_transfer(ct.c_double(z),n,power,ct.c_void_p(a.ctypes.data))
    return a
def angular(z,m,t,u):
    a=np.empty(4)
    kernel().ident_log(*(ct.c_double(x)for x in [z,m,t,u]),ct.c_void_p(a.ctypes.data))
    return a
def hard(z,n=32,power=4):
    # 3 measured pairs, reporting LO and LO times log(s_qqbar).
    x,w=np.polynomial.legendre.leggauss(n)
    x=(1+x)/2
    w=w*power*x**(power-1)/4
    a=x**power/2
    x,b=np.concatenate([a,1-a]),np.concatenate([1-a,a])
    w=np.concatenate([w,w])
    D=b+x*(1-z)
    y=b/D
    g=z*x*y
    A=x*(1-z)/D
    B=b
    w=w*(x*y)**2/(2*D)
    s=np.zeros(2)
    for h,j,k in [(g,A,B),(A,g,B),(B,A,g)]:
        r=w*(2*h+j*j+k*k)/(j*k)
        s+=np.array([sum(r),r@np.log(h)])
    return s
def hard_series(z,count):
    """Born moments of (1, log H) using the z series of a beta function.
    Each invariant has a monomial triple (t, 1-t, 1/(1-zt)).
    """
    from math import comb
    if not (0<z<1 and count>=1):raise ValueError('z or count outside range')
    g=(z,np.array([1,1,1]))
    a=(1-z,np.array([1,0,1]))
    b=(1.,np.array([0,1,0]))
    out=np.zeros(2)
    for (h,H),(p,P),(q,Q) in ((g,a,b),(a,g,b),(b,a,g)):
        for v,V in ((2*h,H),(p*p,2*P),(q*q,2*Q)):
            i,j,k=map(int,np.array([2,2,3])+V-P-Q)
            assert i>=0 and j>=0 and k>=1
            term=v/(2*p*q*(i+j+1)*comb(i+j,i))
            def harm(m):return sum(1./l for l in range(1,m+1))
            u,r,l=H
            log=np.log(h)+u*harm(i)+r*harm(j)-(u+r)*harm(i+j+1)
            for n in range(count):
                out[0]+=term;out[1]+=term*log
                term*=z*(k+n)*(i+n+1)/((n+1)*(i+j+n+2))
                log+=u/(i+n+1)-(u+r)/(i+j+n+2)+l/(k+n)
    return out

def residue():
    return mp.mpf(13)/4-3*mp.zeta(2)+2*mp.zeta(3)
def regions(mode):
    cut=(.005 if mode&16 else .035) if mode&2 else 0.
    mass=(.01 if mode&32 else .0625) if mode&4 else 1.
    return cut,mass
def omit(t):
    if not t:return 0.
    return float(2*(mp.polylog(2,t)-mp.polylog(2,1-t)+
                    (-mp.log(t)-1.5+2*t-t*t/2)*mp.log((1-t)/t)+1.25*(1-2*t)))
def colours(f,g):
    return np.array([f,-f/2-2*g,g])
def matching(four,three,mode=0):
    cut,mass=regions(mode)
    b,pair,all_,same=four
    L=colours(2*all_-4*same,.5*all_-1.5*same)
    E4=(4*(2*float(mp.zeta(2))-7/4)-2*omit(cut))*b*A-1.5*L
    E3=2*float(residue())*A*(three[1]+(np.log(mass)-mass)*three[0])
    return E4,E3
if __name__=='__main__':
    import time,nlo
    z=.5
    print('E0 exact',-2*nlo.identical(z),'residue',residue())
    for n in [6,10,14,20]:
        s=time.time()
        t=moments(z,n)
        k=hard(z,n)
        print(n,time.time()-s,t,k,matching(t,k),flush=True)

