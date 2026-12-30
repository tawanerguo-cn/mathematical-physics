"""Fast variant of v20fan; same exact integer pivot and adjacency test."""
from v20fan import ROOT, rank_minor, supports, reduce, gcd, np, rv_setup
from pathlib import Path
from functools import lru_cache
import json,sys,time,ctypes as c,subprocess
@lru_cache(None)
def library():
    p=ROOT/'build/v20'/('eecdd_static_v2.dll'if sys.platform=='win32' else 'libeecdd_v2.so')
    src=ROOT/'src/v20dd.cpp'
    if not p.exists()or p.stat().st_mtime<src.stat().st_mtime:
        p.parent.mkdir(parents=True,exist_ok=True)
        flags=['-static'] if sys.platform=='win32' else ['-fPIC']
        subprocess.run(['g++','-std=c++17','-O3','-march=native','-shared',*flags,str(src),'-o',str(p)],check=True)
    fn=c.CDLL(str(p)).eecdd
    fn.argtypes=[c.c_int]*2+[c.c_void_p]*4+[c.c_int,c.c_void_p,c.c_int]
    fn.restype=c.c_int
    return fn
def dd(A,stats=None,mode=1):
    ids,V=rank_minor(A)
    assert abs(A).max()<10000 and abs(V).max()<1_000_000
    cA,cV,I=[np.ascontiguousarray(u,dtype=np.int32)for u in (A,V,ids)]
    dst=np.empty((512,A.shape[1]),dtype=np.int32);stat=np.empty(2,dtype=np.int32)
    m=library()(*A.shape,*(u.ctypes.data for u in (cA,cV,I,dst)),len(dst),stat.ctypes.data,mode)
    if m<0:raise ArithmeticError('v20dd',m)
    R=dst[:m].astype(np.int64)
    assert (A@R.T).min()>=0
    if stats is not None:stats.append([m,*map(int,stat)])
    return R
def fast_rays(P,stats=None,mode=1):
    parts=supports(P)
    s=len(parts);n=parts[0].shape[1]
    eye=np.eye(s,dtype=np.int64)
    A=np.vstack([np.c_[p,np.tile(eye[i],(len(p),1))]for i,p in enumerate(parts)])
    V=dd(A,stats,mode)
    R=[tuple(map(int,r[:n])) for r in V if any(r[:n])]
    assert len(R)==len(set(R)) and all(reduce(gcd,t)==1 for t in R)
    return np.array(sorted(R),dtype=np.int64)
