"""Per-component checkpoints for the nine-angle C_F^3 projection."""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[key]='1'
import v20rfseven_guard as guard
if __name__=='__main__':guard.install(930)
from pathlib import Path
from functools import lru_cache
import json,time,sys,shutil,subprocess
from math import factorial
import numpy as np
from scipy.stats import qmc
import v20pure as pure
import v20pure_comp as comp
import v20pure_grid as grid
import v20puregg as pgg
import v20purefour as pf
ROOT=pure.ROOT
DST=ROOT/'results'
WORK=ROOT/'build/v20ninepure'
ANGLES=(.1,.9,.05,.95,.01,.99)
NINE=tuple(sorted([*ANGLES,.25,.5,.75]))
grid.BUILD=WORK/'grid'
pgg.WORK=WORK/'gg'
def get(filename):
    return json.loads((DST/filename).read_text(encoding='utf8'))
def put(filename,q):
    f=DST/filename
    t=f.with_suffix('.part')
    t.write_text(json.dumps(q,indent=1,allow_nan=False)+'\n',encoding='utf8')
    t.replace(f)
def name(z,tag):return f'v20ninepure_{z}_{tag}.json'
def stage(z,tag,fn):
    path=name(z,tag)
    if (DST/path).exists():return get(path)
    print('start',z,tag,guard.usage(),flush=True)
    tic=time.perf_counter()
    q=fn()
    q.update(z=z,tag=tag,elapsed=time.perf_counter()-tic)
    put(path,q)
    print('end',z,tag,round(q['elapsed'],3),guard.usage(),flush=True)
    return q

@lru_cache(None)
def four_exe():
    # The legacy build() hardcodes a shared output directory. Keep both
    # generated header and executable private to the new angular scan.
    folder=WORK/'four'
    folder.mkdir(parents=True,exist_ok=True)
    exe=folder/'purefour.exe'
    src=ROOT/'src'
    deps=[src/s for s in pf.inputs]
    if exe.exists()and exe.stat().st_mtime>=max(f.stat().st_mtime for f in deps):return exe
    def read(file):return (src/file).read_text(encoding='utf8')
    base=read('v20four.cpp').split('inline void kernel(')[0]
    base=base.replace('#include "kernels.hpp"','').replace('#include "v4b_poly.hpp"','')
    gf=read('v4b_poly.hpp').split('inline void gg(')[1].split('{',1)[1].split('const T x302=')[0]
    assert 'const T x301='in gf and 'F[0]+=x301*I;' in read('v4b_poly.hpp')
    base+='\ninline T pure_gf(T a,T b,T c,T d,T e,T f){'+gf
    base+='\nconst T Y=1/((U+f)*(V+f)); return x301*(Y*Y/(4*b*c*d*e));}\n'
    (folder/'v20purefour_base.hpp').write_text(base,encoding='utf8')
    subprocess.run(['g++','-O3','-march=native','-std=c++17','-fno-math-errno','-Isrc',
                    '-I'+str(folder),'src/v20purefour.cpp','-o',str(exe)],cwd=ROOT,check=True)
    return exe

def four(z,n,az=None,mapping=3):
    if az is None:az=-1 if z>.8 else 1
    def getvalue():
        pf.exe=four_exe()
        a=pf.parts(z,n,mapping=mapping,az=az)
        return dict(n=n,az=az,mapping=mapping,parts=a.tolist(),series=a.sum(1).tolist())
    return stage(z,f'gf_{n}_{mapping}_{az}',getvalue)
def interior(z,n,m,h):
    return stage(z,f'in_{n}_{m}_{h}',lambda:comp.interior(z,n,m,h))
def faces(z,n,m,h):
    return stage(z,f'face_{n}_{m}_{h}',lambda:comp.poles(z,n,m,h,scale=0,smooth=True,reduced=True))
def gg(z,power,seed):
    def value():
        engine=qmc.Sobol(7,scramble=True,seed=seed)
        total=np.zeros((6,4));largest=np.zeros(4)
        for _ in range(1<<max(power-14,0)):
            x=engine.random(1<<min(power,14))
            x[x==0]=2**-31
            try:
                y=pgg.batch(x,tiny=1e-40,power=2,mode=26,z=z)
            except ArithmeticError:
                y=pgg.batch(x,tiny=1e-40,power=2,mode=10,z=z)
            except AssertionError:
                # A double-precision sin^2 can round exactly to one.
                y=pgg.batch(x,tiny=1e-40,power=2,mode=10,z=z)
            total+=y.sum(0)
            largest=np.maximum(largest,abs(y.sum(1)).max(0))
        return dict(m=power,seed=seed,rows=(total/2**power).tolist(),peak=largest.tolist())
    return stage(z,f'gg_{power}_{seed}',value)
def soft(gf):
    return 2*np.convolve(np.array(gf['parts'][1][2][1:]),np.convolve([1,-.75,.875,-.9375],[1,-.75,.875,-.9375]))[:4]
def real(z,ex):
    n,m,h,a,b,c,d,p,k,s=ex
    def calc():
        P=interior(z,n,m,h)
        F=faces(z,a,b,c)
        G=four(z,d)
        samples=[gg(z,p,s+j)for j in range(k)]
        gb=np.array([u['rows']for u in samples]).sum(1)
        ggmean=gb.mean(0)+soft(G)
        data=comp.combine(z,P,F,ggmean.tolist(),np.array(G['series']))
        data.update(settings=list(ex),gg_se=(gb.std(0,ddof=1)/k**.5).tolist(),gg_soft=soft(G).tolist(),
                    lattice_error=P['leak'],interior=P['interior'],endpoints=comp.face_totals(F)[:,-1].tolist(),
                    gf=G['series'])
        print('3g',z,data['H5_no_exchange'],'shift',data['crosscheck']['12'],'GGerr',data['gg_se'][3],flush=True)
        return data
    return stage(z,'real_'+'_'.join(map(str,ex)),calc)
LEVELS=[
    (6,5,9,11,10,14,16,13,4,16021),
    (8,7,11,15,16,18,22,16,6,81001),
    (10,9,14,19,21,24,28,18,8,140021)]
def main(args):
    what=args[0]
    if what=='real':
        for level in map(int,args[1].split(',')):
            for z in (list(map(float,args[2:]))or ANGLES):real(z,LEVELS[level])
    else:raise ValueError(what)
if __name__=='__main__':main(sys.argv[1:])
