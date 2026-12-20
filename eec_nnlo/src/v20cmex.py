"""Local four-dimensional C moment of the identical-quark exchange term."""
if __name__=='__main__':
    import v20rfseven_guard as guard
    guard.install(930)
    assert guard.keep
from pathlib import Path
from functools import lru_cache
import ctypes as ct
import os,sys,json,time,subprocess
import numpy as np
from scipy.stats import qmc
import v20ident as old
import v20ident_build as ib
import v20ident_transfer as it
ROOT=Path(__file__).resolve().parents[1]
WORK=ROOT/'build/v20cmex'
RESULTS=ROOT/'results'
WORK.mkdir(parents=True,exist_ok=True)


def save(f,obj):
    tmp=f.with_suffix('.part')
    tmp.write_text(json.dumps(obj,allow_nan=False,indent=1)+'\n',encoding='utf8')
    tmp.replace(f)


def read(f):return json.loads(f.read_text(encoding='utf8'))


@lru_cache(None)
def kernel(precision):
    assert precision in (0,1,2)
    stem='v20cmex'+str(precision)
    header=WORK/'v20ident_data.hpp'
    if not header.exists():header.write_text(ib.header(),encoding='utf8')
    here=(ROOT/'src/v20cmex.cpp').read_text(encoding='utf8')
    trace=(ROOT/'src/v20ident.cpp').read_text(encoding='utf8')
    trace=trace.replace('Event generate(const double*x','template<class F> Event generate(const F*x')
    if precision==2:
        trace=trace.replace('#include <cmath>','#include <cmath>\n#include <quadmath.h>')
        trace=trace.replace('using R=long double;','using R=__float128;')
        for op,q in [('sin','sinq'),('cos','cosq'),('sqrt','sqrtq'),('abs','fabsq')]:
            trace=trace.replace('using std::'+op+';',f'inline R {op}(R x){{return {q}(x);}}')
        trace=trace.replace('std::exp(','expq(')
        trace=trace.replace('3.141592653589793238462643383L','3.141592653589793238462643383279502884Q')
    source=here.replace('#include "v20ident.cpp"',trace)
    code=WORK/(stem+'.cpp')
    dll=WORK/(stem+('.dll'if os.name=='nt'else '.so'))
    if not code.exists() or code.read_text(encoding='utf8')!=source:code.write_text(source,encoding='utf8')
    if not dll.exists()or dll.stat().st_mtime<max(code.stat().st_mtime,header.stat().st_mtime):
        cmd=['g++','-O3','-std=gnu++17','-fno-math-errno','-shared','-mstackrealign'if precision else '-march=native',
            '-static'if os.name=='nt'else'-fPIC','-DWIDE'if precision else '-DFAST',str(code),'-o',str(dll)]
        if precision==2:cmd.extend(['-DCMQUAD','-lquadmath'])
        subprocess.run(cmd,cwd=WORK,check=True)
    dll=ct.CDLL(str(dll));func=dll.cmex_eval
    func.restype=None
    func.argtypes=[ct.c_int,ct.c_void_p,ct.c_int,ct.c_double,ct.c_void_p]
    return func


@lru_cache(None)
def angular(precision):
    kernel(precision)
    path=WORK/('v20cmex'+str(precision)+('.dll'if os.name=='nt'else'.so'))
    func=ct.CDLL(str(path)).cmex_angle
    func.restype=None
    func.argtypes=[ct.c_int,ct.c_void_p,ct.c_int,ct.c_double,ct.c_void_p]
    return func


def raw(x,mode=12,precision=0,mix=-1):
    x=np.ascontiguousarray(x,dtype=np.float64)
    assert x.ndim==2 and x.shape[1]in (8,9)and -1<=mix<=1 and mode<32768
    a=np.empty((len(x),10))
    (kernel if x.shape[1]==8 else angular)(precision)(len(x),x.ctypes.data,mode,mix,a.ctypes.data)
    return a


def points(x,mode=12,chart=0,precision=0,mix=-1):
    if mix>=0:chart=1
    y,w=old.chart(x)if chart==0 else (x.copy(),np.ones(len(x)))
    assert np.min(y)>0 and np.max(y)<1
    z=raw(y,mode,precision,mix)*w[:,None]
    n1=n2=0
    phase=y[:,0]
    if mix>0 and mix<1:
        phase=np.where(phase<mix,phase/mix,((phase-mix)*6/(1-mix))%1)
    edge=np.minimum(phase,1-phase)
    radius=y[:,1]if (mode&2048)else np.ones(len(y))
    if not precision:
        b=(4*y[:,6])%1
        a=np.minimum(y,1-y).min(1)
        test=(a<3e-5)|(b<3e-4)|(np.max(abs(z[:,:2]),1)>2e3)|(z[:,2]>1e7)|~np.isfinite(z).all(1)|(radius<.006)|(edge<.0003)
        n1=int(test.sum())
        if n1:z[test]=raw(y[test],mode,1,mix)*w[test,None]
    if precision<2:
        risky=~np.isfinite(z).all(1)|(z[:,2]>1e12)|(np.max(abs(z[:,:2]),1)>2e5)|(radius<.00015)|(edge<1e-6)
        n2=int(risky.sum())
        if n2:z[risky]=raw(y[risky],mode,2,mix)*w[risky,None]
    if not np.isfinite(z).all():raise FloatingPointError('nonfinite after replay')
    return it.colours(z[:,0],z[:,1]).T,z,(n1,n2)


def pilot():
    for p in range(3):kernel(p)
    x=qmc.Sobol(8,scramble=True,seed=13201).random_base2(15)
    for chart in (0,1):
        for mode in (12,8):
            t=time.time()
            a,r,n=points(x,mode,chart)
            print('pilot',mode,chart,time.time()-t,a.mean(0),a.std(0)/len(x)**.5,n)
            for j in np.argsort(-np.max(abs(a),1))[:4]:
                print(j,x[j],a[j],r[j,2:8])


if __name__=='__main__':pilot()
