"""Quark-tagged detector charts for the mixed photon/colored pair tree."""
from pathlib import Path
from functools import lru_cache
import ctypes as ct
import numpy as np
from scipy.stats import qmc
import subprocess,time,json,sys
ROOT=Path(__file__).resolve().parents[1]
BUILD=ROOT/'build/v20mixreal'
@lru_cache(None)
def lib(long=False):
    BUILD.mkdir(parents=True,exist_ok=True)
    cpp=ROOT/'src/v20mixreal.cpp'
    exe=BUILD/('mixedL.dll'if long else'mixedD.dll')
    if not exe.exists() or any(p.stat().st_mtime>exe.stat().st_mtime for p in [cpp,*[ROOT/'src'/f for f in ['v20mixspin.hpp','v20purespin.hpp']]]):
        subprocess.run(['g++','-O3','-std=c++17','-fno-math-errno','-march=native','-shared','-Isrc',str(cpp),'-o',str(exe)]+(['-DLONG']if long else []),cwd=ROOT,check=True)
    L=ct.CDLL(str(exe))
    fp=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
    I,D=ct.c_int,ct.c_double
    L.point.argtypes=[D,I,I,fp,fp,I];L.point.restype=None
    L.sum.argtypes=[D,I,I,fp,fp,D,D,I,I];L.sum.restype=None
    return L
def point(z,i,data,long=False,mode=0):
    v=np.ascontiguousarray(data,dtype=np.float64).reshape(-1,7)
    r=np.zeros((len(v),20))
    lib(long).point(z,i,len(v),v,r,mode)
    return r
def evaluate(z,i,x,tiny=1e-30,power=1.65,long=False,split=False,mode=0):
    x=np.ascontiguousarray(x,dtype=np.float64).reshape(-1,7)
    r=np.zeros((len(x),16,5)if split else(len(x),5))
    lib(long).sum(z,i,len(x),x,r,tiny,power,int(split),mode)
    return r

def series(z=.5,level=11,count=4,seed=137,charts=range(8),**kw):
    out=[];top=[]
    for j in range(count):
        x=qmc.Sobol(7,scramble=True,seed=seed+j).random_base2(level)
        data=np.array([evaluate(z,i,x,**kw) for i in charts])
        assert np.all(np.isfinite(data))
        out.append(data.mean(1));top.append(np.abs(data).max(1)/len(x))
    out=np.array(out)
    return dict(z=z,level=level,count=count,seed=seed,charts=list(charts),options=kw,
                center=out.mean(0).tolist(),sem=(out.std(0,ddof=1)/np.sqrt(count)).tolist(),
                biggest=np.max(top,0).tolist(),replicas=out.tolist())
if __name__=='__main__':
    n=int(sys.argv[1]);k=int(sys.argv[2])
    seed=int(sys.argv[3])if len(sys.argv)>3 else 137
    t=time.perf_counter()
    r=series(.5,n,k,seed)
    print('time',time.perf_counter()-t,flush=True)
    for a in ('center','sem','biggest'):print(a,np.array(r[a]),flush=True)
    (ROOT/f'results/v20mixreal_{n}_{seed}.json').write_text(json.dumps(r,indent=1,allow_nan=False)+'\n',encoding='utf8')
