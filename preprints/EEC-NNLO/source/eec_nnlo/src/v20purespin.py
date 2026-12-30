"""Thin Python testing interface for the purely Abelian helicity current."""
from pathlib import Path
import ctypes as ct,subprocess
from functools import lru_cache
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
WORK=ROOT/'build/v20purespin'
@lru_cache(None)
def lib():
    WORK.mkdir(exist_ok=True,parents=True)
    f=WORK/'tree.dll'
    source=ROOT/'src/v20purespin.cpp'
    if not f.exists()or f.stat().st_mtime<max(p.stat().st_mtime for p in (source,source.with_suffix('.hpp'),source.with_name('v20purespin_reference.hpp'))):
        subprocess.run(['g++','-std=c++17','-O3','-march=native','-fno-math-errno','-fno-tree-vectorize','-fno-trapping-math',str(source),'-shared','-static-libgcc','-static-libstdc++','-o',str(f)],cwd=WORK,check=True)
    l=ct.CDLL(str(f))
    dp=np.ctypeslib.ndpointer(dtype='float64',flags='C_CONTIGUOUS')
    l.batch.argtypes=[ct.c_int,dp,dp,ct.c_int]
    l.batch.restype=None
    return l
def batch(x,precision=3):
    x=np.ascontiguousarray(np.asarray(x,dtype=float).reshape(-1,14))
    y=np.empty(len(x))
    lib().batch(len(x),x,y,precision)
    return y
def invariants(x):
    A,B=x[:2];u=x[2:5];v=x[5:8]
    spin=np.array([[np.sqrt(A),0],[0,np.sqrt(B)],*zip(np.sqrt(u),np.sqrt(v)*(x[8:11]+1j*x[11:14]))])
    mat=np.abs(spin[:,0,None]*spin[None,:,1]-spin[:,1,None]*spin[None,:,0])**2
    return mat[np.triu_indices(5,1)]
if __name__=='__main__':
    import abel5
    rng=np.random.default_rng(675)
    for i in range(5):
        phi=rng.uniform(-3,3,3)
        x=np.r_[rng.uniform(.1,1,8),np.cos(phi),np.sin(phi)]
        s=invariants(x)
        ref=np.prod(x[:2])**2*np.prod(x[2:8])*abel5.compute(s)/192
        y=batch(x)[0]
        print(y,ref,y/ref)
