"""Resolve the wide double-soft sector in analytic radial coordinates."""
from pathlib import Path
import numpy as np, json, sys, subprocess as sp, ctypes as ct, time
from scipy.stats import qmc
from multiprocessing import Pool
root=Path(__file__).resolve().parents[1]
work=root/'build/v5d5'
def make():
    from v5ad4 import fc
    if not (work/'kernel.f').exists():sp.run([sys.executable,'src/v5d5_build.py','fortran'],cwd=root,check=True)
    src=(root/'src/v5d5.cpp').read_text()
    src=src[:src.index('struct Step')]+src[src.index('static double zs'):src.index('extern "C" void testpoint')]
    src=src.replace('double','Real').replace('max(low[i],.001*trigger[i])','max(low[i],Real(.001)*trigger[i])')
    (work/'softbase.hpp').write_text('using ldbl=long double;\n'+src)
    for ld,name in enumerate(('double','long double')):
        flags=['-O3','-march=native','-fPIC','-fno-math-errno']
        sp.run(fc()+flags+(['-freal-8-real-10'] if ld else [])+['-ffixed-line-length-72','-c','kernel.f','-o',f'soft{ld}.o'],check=True,cwd=work)
        sp.run(['g++',*flags,'-DReal='+('ldbl' if ld else 'double'),'-std=c++17','-shared','-I.',root/'src/v5soft.cpp',f'soft{ld}.o','-l:libgfortran.so.5','-o',f'soft{ld}.so'],cwd=work,check=True)
def run(task):
    seed,power,ld,mode,start,bins=task
    fun=ct.CDLL(str(work/f'soft{ld}.so')).radial
    x=qmc.Sobol(8,seed=seed).random_base2(power)
    y=np.zeros((len(x),bins,10))
    fun(len(x),ct.c_void_p(x.ctypes.data),ct.c_void_p(y.ctypes.data),bins,start,mode)
    assert np.isfinite(y).all()
    return dict(task=task,mean=y[:,:,:9].mean(0).tolist(),peak=(np.abs(y[:,:,:6]).max(0)/len(x)).tolist(),err=y[:,:,9].max())
def scan(seed,power,n,k,ld,mode,start,bins):
    rows=[];t=time.time()
    path=root/'data'/f'v5soft_{seed}_{power}_{ld}_{mode}.jsonl'
    with Pool(k) as p,path.open('w') as f:
        for row in p.imap(run,[(seed+i,power,ld,mode,start,bins) for i in range(n)]):
            print(json.dumps(row),file=f,flush=True);rows.append(row['mean'])
            x=np.array(rows)[:,:,0];print(len(x),round(time.time()-t,2),x.mean(0).round(6),x.std(0).round(6)/np.sqrt(max(1,len(x)-1)),row['err'],flush=True)
if __name__=='__main__':
    if sys.argv[1]=='build':make()
    else:scan(*map(int,sys.argv[1:]))
