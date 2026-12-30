"""Mixed-color GG Mellin moments. Single-thread scrambled Sobol integration."""
from pathlib import Path
import ctypes as ct,json,subprocess,time
from functools import lru_cache
import numpy as np
from scipy.stats import qmc
ROOT=Path(__file__).resolve().parents[1]
WORK=ROOT/'build/v20mixgg'

@lru_cache(None)
def lib(prec=False):
    WORK.mkdir(exist_ok=True,parents=True)
    f=WORK/('v20mixgg_long.dll' if prec else 'v20mixgg.dll')
    source=ROOT/'src/v20mixgg.cpp'
    deps=[source,source.with_name('v20mixspin.hpp'),source.with_name('v20purespin.hpp')]
    if not f.exists()or f.stat().st_mtime<max(p.stat().st_mtime for p in deps):
        subprocess.run(['g++','-std=c++17','-O3','-march=native','-fno-math-errno',
                        '-fno-tree-vectorize','-fno-trapping-math',str(source),'-shared',
                        '-static-libgcc','-static-libstdc++','-o',str(f)]+(['-DMIXGG_LONG']if prec else []),cwd=WORK,check=True)
    l=ct.CDLL(str(f))
    dp=np.ctypeslib.ndpointer(dtype='float64',flags='C_CONTIGUOUS')
    l.sample.argtypes=[ct.c_int,dp,dp,ct.c_double,ct.c_double,ct.c_double,ct.c_int]
    l.sample.restype=None
    l.local.argtypes=[ct.c_int,dp,dp,ct.c_double,ct.c_double]
    l.local.restype=None
    return l

def local(x,z=.5,tiny=1e-30,prec=False):
    x=np.ascontiguousarray(np.asarray(x,dtype=float).reshape(-1,7))
    y=np.zeros((len(x),12,2))
    lib(prec).local(len(x),x,y,z,tiny)
    return y

def batch(x,z=.5,tiny=1e-30,power=2,mode=443,prec=False):
    x=np.ascontiguousarray(np.asarray(x,dtype=float).reshape(-1,7))
    if not (0<z<1) or not np.all((x>0)&(x<1)):
        raise ValueError("Require 0 < z < 1 and open-unit-cube quadrature nodes")
    if mode&2048 and mode&2 and not mode&8:
        raise ValueError("Clustered phase is restricted to the gamma-i branch. Use independent polar angles for ij.")
    y=np.zeros((len(x),5,4))
    lib(prec).sample(len(x),x,y,z,tiny,power,mode)
    if not np.isfinite(y).all():
        where=np.argwhere(~np.isfinite(y))[0]
        raise ValueError((x[where[0]],y[where[0]]))
    return y

def soft_base(z=.5):
    dat=max((ROOT/'results').glob(f'v20mixfour_{z}_*.json'),key=lambda f:int(f.stem.split('_')[-1]))
    g=2*np.array(json.loads(dat.read_text(encoding='utf8'))['parts'][1][2][2:])
    a=[1,-.75,.875]
    return np.r_[0,np.convolve(g,np.convolve(a,a))[:3]],g

def run(m=12,n=3,seed=1943,power=2,mode=443,z=.5):
    start=time.perf_counter()
    soft,g=soft_base(z)
    print('expected soft',g,soft,flush=True)
    seq=[]
    for j in range(n):
        x=qmc.Sobol(7,scramble=True,seed=seed+j).random_base2(m)
        y=batch(x,z,power=power,mode=mode)
        k=y[:,:4].sum(1)
        v=np.c_[k,y[:,4,3]]
        if not j:
            print(y.mean(0))
            for t in [3,4]:
                i=np.argmax(abs(v[:,t]))
                print('worst',x[i],v[i],y[i,:,3],flush=True)
        seq.append(y.mean(0))
        print(j,'avg',v.mean(0),'sem iid',v.std(0)/len(v)**.5,'soft',y[:,4,:3].mean(0),round(time.perf_counter()-start,2),flush=True)
    r=np.mean(seq,axis=0)
    print('avg',r,'replica sem',np.std(seq,axis=0,ddof=1)/n**.5)
    s=np.array(seq)[:,:4].sum(1)
    print('gamma',s.mean(0),s.std(0,ddof=1)/n**.5)
    print('ij',soft+np.r_[0,0,0,r[4,3]])
    print('total',s.mean(0)+soft+np.r_[0,0,0,r[4,3]])
    return np.array(seq)

if __name__=='__main__':
    import sys
    run(*map(int,sys.argv[1:]))
