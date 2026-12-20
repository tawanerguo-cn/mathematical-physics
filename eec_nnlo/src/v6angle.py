"""Evaluate cut D5 density, pointwise, plus two null tests and a second IBP estimator."""
import ctypes as ct, numpy as np, subprocess,sys,json,time,os,csv
from pathlib import Path
from scipy.stats import qmc
from scipy.special import hyp2f1
from multiprocessing import Pool
base=Path(__file__).resolve().parents[1]
work=base/'build/v6angle'
zs=np.array([.01,.05,.1,.25,.5,.75,.9,.95,.99])
mode=os.getenv('V6MODE','full')
assert mode in ['sparse','full','primary']
def build():
    work.mkdir(exist_ok=True,parents=True)
    old=base/'build/v5d5/kernel.o'
    if not old.exists():subprocess.run([sys.executable,'src/v5d5_build.py'],check=True,cwd=base)
    (work/'flowbase.hpp').write_text((base/'src/v5d5.cpp').read_text().split('static double zs[]')[0])
    s=(base/'src/v5score.cpp').read_text().split('static constexpr int D=38;')[0]
    s=s.replace('static void collect','static bool useful;\nstatic void collect').replace('cur=&out;', 'useful=true;cur=&out;')
    s=s.replace('for(int k=0;k<out.n;k++)out.w[k]*=J/128;', 'useful=(J!=0);for(int k=0;k<out.n;k++)out.w[k]*=J/128;')
    s=s.replace('static double mapped_min;', 'static double mapped_min,gatecut;').replace('mapped_min=1;', 'mapped_min=1;gatecut=cut;')
    s=s.replace('mapped_min=min(mapped_min,y);','if(y<2*gatecut){double x=clamp(y/gatecut-1.,0.,1.);mapped_min*=x*x*x*(10+x*(6*x-15));}')
    s=s.replace('double a=clamp(mapped_min/cut-1.,0.,1.);','double a=0;').replace('J*=a*a*a*(10+a*(6*a-15));','J*=mapped_min;')
    (work/'anglebase.hpp').write_text(s)
    subprocess.run(['g++','-D'+mode.upper(),'-O3','-march=native','-std=c++17','-fno-math-errno','-fPIC','-shared','-I.',str(base/'src/v6angle.cpp'),str(old),'-l:libgfortran.so.5','-o',mode+'.so'],check=True,cwd=work)
def batch(args):
    power,cut,h,seed,a=args
    fun=ct.CDLL(str(work/(mode+'.so'))).project6
    x=qmc.Sobol(9,seed=seed).random_base2(power);n=len(x)
    y=np.zeros((n,59))
    fun(n,ct.c_void_p(x.ctypes.data),ct.c_void_p(y.ctypes.data),ct.c_double(h),ct.c_double(cut),ct.c_double(a))
    assert np.isfinite(y).all()
    return dict(power=power,cut=cut,h=h,seed=seed,a=a,avg=y.mean(0).tolist(),peak=(abs(y).max(0)/n).tolist(),gnerr=max(y[:,55]),near=int(sum(y[:,54])),near1=int(sum(y[:,58])))
def run(file,n,power,cut,h,k,seed=66131,a=.0001):
    t=time.monotonic()
    with Pool(k) as pool,open(base/file,'w') as out:
        for j,r in enumerate(pool.imap(batch,[(power,cut,h,seed+i,a) for i in range(n)])):
            print(json.dumps(r),file=out,flush=True)
            print(j+1,round(time.monotonic()-t,2),r['avg'][22],r['near'],r['near1'],flush=True)
def read(path):
    return [json.loads(r) for r in (base/path).read_text().splitlines()]
def show(path):
    rows=read(path)
    x=np.array([r['avg'] for r in rows]);se=x.std(0)/max(1,len(rows)-1)**.5
    avg=x.mean(0)
    print('all',len(x),'near',sum(r['near'] for r in rows),'I0',avg[56],se[56])
    for i,z in enumerate(zs):
        print(z,[(round(float(avg[j]),6),round(float(se[j]),6)) for j in range(i,54,9)],hyp2f1(3,3,8,z)/504 if rows[0]['cut']==0 else '')
if __name__=='__main__':
    if sys.argv[1]=='build':build()
    elif sys.argv[1]=='show':show(sys.argv[2])
    else:
        _,file,n,p,cut,h,k,*rest=sys.argv
        run(file,int(n),int(p),float(cut),float(h),int(k),*([int(rest[0])]+[float(i) for i in rest[1:]] if rest else []));show(file)
