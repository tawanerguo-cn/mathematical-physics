import ctypes as ct, numpy as np, subprocess,sys,json,time
from pathlib import Path
from scipy.stats import qmc
from scipy.special import hyp2f1
from multiprocessing import Pool
base=Path(__file__).resolve().parents[1]
work=base/'build/v5d5'
def build():
    (work/'flowbase.hpp').write_text((base/'src/v5d5.cpp').read_text().split('static double zs[]')[0])
    subprocess.run(['g++','-O3','-march=native','-std=c++17','-fno-math-errno','-fPIC','-shared','-I.',str(base/'src/v5score.cpp'),'kernel.o','-l:libgfortran.so.5','-o','score.so'],check=True,cwd=work)
def batch(args):
    power,cut,h,seed=args
    fun=ct.CDLL(str(work/'score.so')).project5
    x=qmc.Sobol(9,seed=seed).random_base2(power);n=len(x)
    y=np.zeros((n,38))
    fun(n,ct.c_void_p(x.ctypes.data),ct.c_void_p(y.ctypes.data),ct.c_double(h),ct.c_double(cut))
    assert np.isfinite(y).all()
    return dict(power=power,cut=cut,h=h,seed=seed,avg=y.mean(0).tolist(),peak=(abs(y).max(0)/n).tolist(),gnerr=max(y[:,36]),near=int(sum(y[:,37])))
def run(file,n,power,cut,h,k,seed=65131):
    t=time.monotonic()
    runs=[]
    with Pool(k) as pool,open(base/file,'w') as out:
        for r in pool.imap(batch,[(power,cut,h,seed+i) for i in range(n)]):
            print(json.dumps(r),file=out,flush=True)
            runs.append(r['avg'])
            print(len(runs),round(time.monotonic()-t,2),np.mean(runs,0)[[4,13,22,31]],np.std(runs,0)[[4,13,22,31]]/max(1,len(runs)-1)**.5,r['near'],flush=True)
def show(path):
    rows=[json.loads(r) for r in (base/path).read_text().splitlines()]
    x=np.array([r['avg'] for r in rows]);se=x.std(0)/max(1,len(rows)-1)**.5
    a=x.mean(0)
    for i,z in enumerate([.01,.05,.1,.25,.5,.75,.9,.95,.99]):
        print(z,'smooth,correction,check,full',[(round(a[j],7),round(se[j],7)) for j in range(i,36,9)],hyp2f1(3,3,8,z)/504 if rows[0]['cut']==0 else '')
if __name__=='__main__':
    if sys.argv[1]=='build':build()
    elif sys.argv[1]=='show':show(sys.argv[2])
    else:
        _,file,n,p,cut,h,k=sys.argv
        run(file,int(n),int(p),float(cut),float(h),int(k));show(file)
