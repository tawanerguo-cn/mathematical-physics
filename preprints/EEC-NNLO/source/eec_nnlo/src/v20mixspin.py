"""Mixed-color ordered pair. Input A,B,u[3],v[3],cos[3],sin[3], optionally Re,Im <12>."""
from pathlib import Path
import ctypes as ct,subprocess
from functools import lru_cache
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
WORK=ROOT/'build/v20mixspin'
@lru_cache(None)
def lib():
    WORK.mkdir(exist_ok=True,parents=True)
    f=WORK/'tree.dll'
    source=ROOT/'src/v20mixspin.cpp'
    if not f.exists()or f.stat().st_mtime<max(p.stat().st_mtime for p in (source,source.with_suffix('.hpp'),source.with_name('v20purespin.hpp'))):
        subprocess.run(['g++','-std=c++17','-O3','-march=native','-fno-math-errno','-fno-tree-vectorize','-fno-trapping-math',str(source),'-shared','-static-libgcc','-static-libstdc++','-o',str(f)],cwd=WORK,check=True)
    l=ct.CDLL(str(f))
    dp=np.ctypeslib.ndpointer(dtype='float64',flags='C_CONTIGUOUS')
    l.batch.argtypes=[ct.c_int,dp,dp,ct.c_int,ct.c_int]
    l.batch.restype=None
    return l
def batch(x,precision=1,limit=False):
    x=np.atleast_2d(np.ascontiguousarray(np.asarray(x,dtype=float)))
    assert x.ndim==2 and x.shape[1]in (14,16)
    if limit:
        assert x.shape[1]==16
        x=np.ascontiguousarray(np.c_[x,np.zeros(len(x))])
    y=np.empty(len(x))
    lib().batch(len(x),x,y,precision,x.shape[1])
    return y
def fourvectors(x):
    A,B=x[:2];u=x[2:5];v=x[5:8];t=np.sqrt(u*v)
    return np.array([[A/2,0,0,A/2],[B/2,0,0,-B/2],*zip((u+v)/2,t*x[8:11],t*x[11:14],(u-v)/2)])
def ref(x):
    import pure5_bg as bg
    p=fourvectors(x)
    W,_=bg.gram(p,ward=False)
    a=[i for i,k in enumerate(bg.orders)if k.index(3)<k.index(4)]
    b=[i for i in range(6)if i not in a]
    factor=(x[0]*x[1])**2*x[2]*x[5]*np.sqrt(x[3]*x[4]*x[6]*x[7])*2*bg.dot(p[3],p[4])
    return -3*W[np.ix_(a,b)].sum()*factor/192
if __name__=='__main__':
    rng=np.random.default_rng(123)
    for i in range(8):
        p=rng.uniform(-3,3,3)
        x=np.r_[rng.uniform(.1,1,8),np.cos(p),np.sin(p)]
        y=batch(x)[0];v=ref(x)
        print(i,y,v,y/v)
