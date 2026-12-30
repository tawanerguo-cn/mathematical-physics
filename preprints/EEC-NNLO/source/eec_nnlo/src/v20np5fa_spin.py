"""Vector batch interface and test support for the ordered axial-gauge tree."""
import numpy as np
import ctypes as ct
import subprocess
from itertools import combinations
from pathlib import Path
from functools import lru_cache
root=Path(__file__).resolve().parents[1]
work=root/'build/v20np5fa'
def build(name,extra=(),flags=()):
    work.mkdir(parents=True,exist_ok=True)
    stem='v20np5fa_'+name
    path=work/(stem+'.dll')
    deps=[root/'src'/u for u in [stem+'.cpp','v20np5fa_spin.hpp','v20purespin.hpp',*extra]]
    if not path.exists()or any(p.stat().st_mtime>path.stat().st_mtime for p in deps):
        subprocess.run(['g++','-shared','-std=c++17','-O3','-march=native','-fno-math-errno','-Isrc',*flags,
                        str(deps[0]),'-o',str(path)],cwd=root,check=True)
    return ct.CDLL(str(path))
@lru_cache(None)
def lib():
    h=build('spin')
    h.spin.argtypes=[ct.c_int,ct.c_void_p,ct.c_void_p,ct.c_int]
    h.spin.restype=None
    return h
def pack(p,q,e,d=None):
    x=np.empty((len(e),45))
    x[:,:25]=np.stack([p.real,p.imag,q.real,q.imag,e],axis=-1).reshape(len(e),25)
    if d is None:d=np.array([p[:,i]*q[:,j]-p[:,j]*q[:,i]for i,j in combinations(range(5),2)]).T
    x[:,25:]=np.stack([d.real,d.imag],axis=-1).reshape(len(e),20)
    return x
def evaluate(x,prec=0):
    x=np.ascontiguousarray(x,dtype=np.float64)
    assert x.shape[1]==45
    o=np.empty(len(x))
    lib().spin(len(x),x.ctypes.data,o.ctypes.data,prec)
    return o
