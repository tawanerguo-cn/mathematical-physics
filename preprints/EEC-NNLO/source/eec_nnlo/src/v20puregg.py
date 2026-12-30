"""Open-angle GG integration. Single-threaded scrambled Sobol quadrature."""
import ctypes as ct
from functools import lru_cache
from pathlib import Path
import json,subprocess,time
import numpy as np
from scipy.stats import qmc

ROOT=Path(__file__).resolve().parents[1]
WORK=ROOT/'build'/'v20puregg'
REFERENCE=9.071195256637113


def soft_base(z=.5):
    tab=json.loads((ROOT/'results/v20purefour.json').read_text(encoding='utf8'))
    best=max(tab['points'][str(z)]['estimates'],key=lambda r:r['config']['n'])
    g=best['pairs'][1][2][1:]
    axis=[1,-3/4,7/8,-15/16]
    return 2*np.convolve(g,np.convolve(axis,axis))[:4]


@lru_cache(None)
def lib(fast=False):
    WORK.mkdir(exist_ok=True,parents=True)
    f=WORK/('v20puregg_fast.dll' if fast else 'v20puregg.dll')
    source=ROOT/'src/v20puregg.cpp'
    deps=[source,ROOT/'src/v20purespin.hpp',ROOT/'src/v20puregg_boost.hpp']
    if not f.exists()or f.stat().st_mtime<max(p.stat().st_mtime for p in deps):
        subprocess.run(['g++','-std=c++17','-O3','-march=native','-fno-math-errno',
                        '-fno-trapping-math',str(source),'-shared','-static-libgcc',
                        '-static-libstdc++','-o',str(f)]+(['-DGG_FAST'] if fast else []),cwd=WORK,check=True)
    l=ct.CDLL(str(f))
    dp=np.ctypeslib.ndpointer(dtype='float64',flags='C_CONTIGUOUS')
    l.sample.argtypes=[ct.c_int,dp,dp,ct.c_double,ct.c_double,ct.c_int]
    l.angle.argtypes=[ct.c_double]
    l.angle.restype=None
    l.sample.restype=None
    l.lead.argtypes=[ct.c_int,dp,dp,ct.c_double]
    l.lead.restype=None
    l.local.argtypes=l.face.argtypes=[ct.c_int,dp,dp]
    l.local.restype=l.face.restype=None
    return l


def leading(n,tiny=1e-44,smooth=False,z=.5):
    t,w=np.polynomial.legendre.leggauss(n)
    t=(1+t)/2
    if smooth:
        w=w*np.pi*np.sin(np.pi*t)/2
        t=np.sin(np.pi*t/2)**2
    grid=np.ascontiguousarray(np.stack(np.meshgrid(t,t,t,indexing='ij'),axis=-1).reshape(-1,3))
    y=np.empty((len(grid),2))
    lib().angle(z)
    lib().lead(len(grid),grid,y,tiny)
    return np.einsum('ijka,i,j,k->a',y.reshape(n,n,n,2),w,w,w)/8


def batch(x,tiny=1e-44,power=2,mode=1,z=.5):
    assert z==.5 or mode&8
    x=np.ascontiguousarray(np.asarray(x,dtype=float).reshape(-1,7))
    y=np.empty((len(x),6,4))
    dll=lib(bool(mode&16))
    dll.angle(z)
    dll.sample(len(x),x,y,tiny,power,mode)
    assert np.isfinite(y).all()
    return y


def run(m=11,n=2,seed=193,power=2,mode=1):
    begin=time.perf_counter()
    seq=[]
    for j in range(n):
        x=qmc.Sobol(7,scramble=True,seed=seed+j).random_base2(m)
        y=batch(x,power=power,mode=mode)
        T=y.sum(axis=1)+(soft_base() if mode&2 else 0)
        print(j,T.mean(0),T.std(0)/len(T)**.5,'sec',round(time.perf_counter()-begin,2),flush=True)
        if j==0:
            print(y.mean(0),flush=True)
            i=np.argmax(abs(T[:,-1]))
            print('worst',x[i],T[i],flush=True)
        seq.append(y.mean(0))
    return np.array(seq)


if __name__=='__main__':
    import sys
    T=run(*map(int,sys.argv[1:])).sum(1)
    print('avg',T.mean(0)+(soft_base()if len(sys.argv)>5 and int(sys.argv[5])&2 else 0),T.std(0)/len(T)**.5,flush=True)
