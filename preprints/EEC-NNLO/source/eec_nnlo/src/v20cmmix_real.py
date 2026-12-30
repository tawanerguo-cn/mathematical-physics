"""C-weighted FFA three-gluon remainder. Independent Sobol scrambles."""
from v20cmmix import *
from scipy.stats import qmc
import ctypes as ct,subprocess
@lru_cache(None)
def lib(prec=False):
    BUILD.mkdir(parents=True,exist_ok=True)
    cpp=ROOT/'src/v20cmmix_real.cpp'
    exe=BUILD/('realL.dll' if prec else 'realD.dll')
    if not exe.exists()or any((ROOT/'src'/f).stat().st_mtime>exe.stat().st_mtime
                              for f in ('v20cmmix_real.cpp','v20cmmix_interior.hpp','v20mixspin.hpp','v20purespin.hpp')):
        subprocess.run(['g++','-O3','-march=native','-std=c++17','-fno-tree-vectorize','-fno-math-errno',
                      '-mstackrealign','-fno-trapping-math','-shared',str(cpp),
                      '-static-libgcc','-static-libstdc++','-o',str(exe)]+(['-DCMMIX_EXT']if prec else []),check=True,cwd=ROOT)
    dll=ct.CDLL(str(exe))
    fp=np.ctypeslib.ndpointer(dtype='float64',flags='C_CONTIGUOUS')
    dll.point.argtypes=[ct.c_int,fp,fp];dll.point.restype=None
    dll.sample.argtypes=[ct.c_int,fp,fp,ct.c_double,ct.c_double,ct.c_int];dll.sample.restype=None
    dll.interior.argtypes=[ct.c_int,fp,fp,fp,ct.c_double,ct.c_int];dll.interior.restype=None
    return dll
def point(x,prec=False):
    x=np.ascontiguousarray(x,dtype=np.float64).reshape(-1,8)
    y=np.empty((len(x),21))
    lib(prec).point(len(x),x,y)
    return y
def batch(x,power=2.3,mode=1,tiny=1e-26,prec=False):
    x=np.ascontiguousarray(x,dtype=np.float64).reshape(-1,8)
    y=np.empty((len(x),4,5))
    lib(prec).sample(len(x),x,y,power,tiny,mode)
    if not np.isfinite(y).all():raise ArithmeticError(x[~np.isfinite(y).all((1,2))])
    return y

def run(n,k,seed,power=2.3,mode=1,tiny=1e-26,prec=False):
    label=f'v20cmmix_num_{n}_{seed}_{mode}'
    cfg=dict(n=n,seed=seed,power=power,mode=mode,tiny=tiny,prec=prec)
    tab=read(label)if (ROOT/'results'/(label+'.json')).is_file()else dict(config=cfg,rows=[])
    assert tab['config']==cfg
    for j in range(len(tab['rows']),k):
        start=time.perf_counter()
        g=qmc.Sobol(8,scramble=True,seed=seed+j)
        total=np.zeros((4,5));peak=np.zeros(4);worst=np.zeros((4,8))
        for s in range(1<<max(0,n-13)):
            x=g.random(1<<min(n,13));x[x==0]=2.**-31
            y=batch(x,power,mode,tiny,prec)
            total+=y.sum(0)/(1<<n)
            for h in range(4):
                i=np.argmax(abs(y[:,h,4]))
                v=abs(y[i,h,4])/(1<<n)
                if v>peak[h]:peak[h]=v;worst[h]=x[i]
        d=dict(seed=seed+j,values=total.tolist(),peak=peak.tolist(),worst=worst.tolist(),
              seconds=time.perf_counter()-start)
        tab['rows'].append(d)
        print(n,j,round(d['seconds'],2),'inactive',np.round(total[0],4),'active',np.round(total[1:].sum(0),4),'peak',peak,flush=True)
        save(label,tab)
    return tab
if __name__=='__main__':
    n,k,seed,mode=map(int,sys.argv[1:5])
    run(n,k,seed,float(sys.argv[5]),mode)
