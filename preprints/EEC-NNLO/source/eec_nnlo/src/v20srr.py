"""Connected singlet RR at fixed angle, local recoil R_P, kappa and a^3 stripped.

Channels already carry multiplicities 2,4,4. Default finite levels are numerical
estimates. See v20srr_moment.py for exact moment terms and derivations/v20srr.md.
"""
from pathlib import Path
from functools import lru_cache
import ctypes as ct
import numpy as np
from scipy.stats import qmc
from scipy.special import hyp2f1
import time,subprocess,json
ROOT=Path(__file__).resolve().parents[1]
WORK=ROOT/'build/v20srr'
LIB=WORK/'kernel.dll'
CHANNELS=('same','cross','qg')
def build():
    WORK.mkdir(exist_ok=True,parents=True)
    text=(ROOT/'src/singlet_eik_wick.hpp').read_text(encoding='utf-8')
    assert text.count('T sum=0;')==1
    (WORK/'srr_wick.hpp').write_text(text.replace('T sum=0;','T sum{};'),encoding='utf-8')
    # MinGW on this host spills 256/512-bit temporaries onto a 16-byte stack.
    # Keep all arithmetic intact and select unaligned moves in our own assembly.
    asm=WORK/'kernel.s'
    subprocess.run(['g++','-O2','-std=c++17','-march=native','-fno-math-errno','-fno-tree-vectorize',
                    '-mprefer-vector-width=128','-Ibuild/v20srr','src/v20srr.cpp','-S','-o',str(asm)],
                   cwd=ROOT,check=True)
    safe=WORK/'kernel_safe.s'
    s=asm.read_text(encoding='utf-8')
    safe.write_text(s.replace('vmovdqa','vmovdqu').replace('vmovapd','vmovupd').replace('vmovaps','vmovups'),encoding='utf-8')
    subprocess.run(['g++',str(safe),'-shared','-static-libgcc','-static-libstdc++','-o',str(LIB)],cwd=ROOT,check=True)
@lru_cache(None)
def lib():
    if not LIB.exists()or any(p.stat().st_mtime>LIB.stat().st_mtime for p in (ROOT/'src/v20srr.cpp',ROOT/'src/singlet_eik_wick.hpp')):build()
    f=ct.CDLL(str(LIB))
    dp=np.ctypeslib.ndpointer(dtype='float64',flags='C_CONTIGUOUS')
    f.batch.argtypes=[ct.c_int,ct.c_double,dp,ct.c_int,dp,dp,ct.c_int,ct.c_double]
    f.batch.restype=None
    return f

@lru_cache(None)
def radial_rule(n,mapping=2):
    x,h=np.polynomial.legendre.leggauss(n)
    t=(1+x)/2;r=(1-x)/2
    a=t**mapping;b=r**mapping
    q=a/(a+b);p=b/(a+b)
    w=h*mapping*(t*r)**(mapping-1)/(2*(a+b)**2)
    return np.ascontiguousarray(np.column_stack((q,p,w)),dtype='float64')
def batch(z,points,n=24,mapping=2,risk=2.e-8,slow=False,direct=False,rule=None):
    p=np.ascontiguousarray(points,dtype='float64')
    if not (0<float(z)<1 and p.ndim==2 and p.shape[1]==(12 if direct else 6)):
        raise ValueError('open angle and a matrix of interior recoil coordinates required')
    q=radial_rule(n,mapping)if rule is None else np.ascontiguousarray(rule,dtype='float64')
    if q.ndim!=2 or q.shape[1]!=3:raise ValueError('bad radial rule')
    out=np.empty((len(p),5))
    lib().batch(len(p),float(z),p,len(q),q,out,2*int(direct)+int(slow),risk)
    if not np.isfinite(out).all():raise ArithmeticError('nonfinite shape, no sample dropped')
    return out
def net(m,seed):
    return qmc.Sobol(6,seed=seed,scramble=True,bits=52).random_base2(m)
def component(values):
    out={k:float(v)for k,v in zip(CHANNELS,values)}
    out['total']=sum(out.values())
    return out
def estimate(z,m=14,n=24,rep=4,seed=271803,**kwargs):
    if not(2<=m<=22 and rep>=2):raise ValueError
    start=time.time()
    rows=[];peak=0.;rescued=0
    for j in range(rep):
        v=net(m,seed+j)
        result=batch(z,v,n,**kwargs)
        peak=max(peak,float(np.max(abs(result[:,:3]))))
        rescued+=int(result[:,4].sum())
        rows.append([x[:4].tolist()for x in (result[:len(result)//2].mean(0),result.mean(0))])
    a=np.array(rows);T=np.column_stack((a[:,1,:3],a[:,1,:3].sum(axis=1)))
    return dict(z=str(z),m=m,radial=n,rep=rep,seed=seed,mean=component(a[:,1].mean(0)),
            half=component(a[:,0].mean(0)),se=dict(zip((*CHANNELS,'total'),map(float,T.std(0,ddof=1)/rep**.5))),
            phase=float(a[:,1,3].mean()),phase_exact=float(hyp2f1(3,3,8,float(z))/322560),
            peak=peak,rescued=rescued,seconds=time.time()-start,per_seed=a[:,1].tolist())
def evaluate(z,level=3):
    """Return same, cross, qg and total, all three multiplicities included."""
    if level not in range(1,7):raise ValueError('level in 1..6 required')
    return estimate(z,m=10+2*level,n=16+8*level,rep=4)['mean']

def evaluate_moments(z,order=3,radial_nodes=24):
    """Deterministic conditional moments. Only radial logarithms are approximated here."""
    from v20srr_nested import evaluate as deterministic
    return deterministic(z,N=order,n=radial_nodes)['finite']

def enclose_moments(z,order=1,bits=480):
    """Arb enclosures of one finite projection, not the infinite series."""
    from v20srr_arb import finite
    return finite(z,N=order,bits=bits)['values']
