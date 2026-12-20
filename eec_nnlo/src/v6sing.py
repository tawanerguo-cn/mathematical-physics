"""Singlet, h=1 logit probes and 2z(1-z) moment, all cuts divided by kappa."""
from pathlib import Path
import json,sys,ctypes as ct,subprocess,time
import numpy as np
from scipy.stats import qmc
from v5probe import project,z as zs
root=Path(__file__).resolve().parents[1]; work=root/'build/v6sing'; work.mkdir(parents=True,exist_ok=True)
def build():
    from reference_rr_gen import generate
    if not (work/'reference_rr.hpp').exists():
        generate(work/'reference_rr.hpp')
    c=(root/'src/reference_rr_mom.cpp').read_text()
    c=c[:c.index('    T zp=base;')]+r'''
    if(z<=0||u<=0) return;
    T t=std::log(z/u);
    static const T z0[]={.01L,.05L,.1L,.25L,.5L,.75L,.9L,.95L,.99L};
    static const auto l=[](){std::array<T,9> a;for(int k=0;k<9;k++)a[k]=std::log(z0[k]/(1-z0[k]));return a;}();
    for(int k=0;k<9;k++){
        T r=t-l[k],d=r*r;
        T s=std::exp(-d/2)*(d*d-10*d+15)/(8*2.50662827463100050242L*z0[k]*(1-z0[k]));
        out[3+k]+=coeff*(ei*ej/2)*s;
    }
'''+c[c.index('}\n\ntemplate<class T> void calc'):]
    (work/'rr.cpp').write_text(c)
    subprocess.run(['g++','-std=c++17','-O3','-fPIC','-shared','-fno-math-errno','rr.cpp','-o','rr.so'],check=True,cwd=work)

def rr(v):
    if not hasattr(rr,'proc'):
        rr.proc=ct.CDLL(str(work/'rr.so')).rr_mom
        rr.proc.argtypes=[ct.c_int,ct.c_void_p,ct.c_void_p,ct.c_int,ct.c_int]
        rr.proc.restype=None
    v=np.ascontiguousarray(v)
    out=np.empty((len(v),12))
    rr.proc(len(v),v.ctypes.data,out.ctypes.data,0,1)
    out[:,2]/=3
    return out

def weight4(p,w,j):
    m=np.zeros((len(p),12));m[:,0]=j;m[:,1]=w
    n=p[:,:,1:]/p[:,:,:1]
    for i in range(4):
        for k in range(i+1,4):
            a,b=n[:,i],n[:,k]
            s=((a-b)**2).sum(axis=1)
            u=((a+b)**2).sum(axis=1)
            z=s/(s+u);l=np.log(s/u)
            h=w*2*p[:,i,0]*p[:,k,0]
            m[:,2]+=h*2*z*(1-z)
            m[:,3:]+=h[:,None]*project(l)
    return m

def box(v):
    from singlet_box_mc import gluon_first,batch
    p,j=gluon_first(v.T)
    return weight4(p,j*batch(p),j)

def rv(v):
    from singlet_rv_mc import four
    from singlet_rv import sym
    p,j=four(v.T)
    return weight4(p,j*sym(p)['matched'],j)

def block(fn,seed,n):
    q=qmc.Sobol(8 if fn=='rr' else 5,scramble=True,bits=52,seed=seed)
    vec=[];peak=np.zeros(12)
    h=min(n,13 if fn=='rr' else 10)
    for _ in range(1<<(n-h)):
        y=globals()[fn](q.random(1<<h))
        assert np.isfinite(y).all()
        vec.append(y.mean(0));peak=np.maximum(peak,np.max(abs(y),axis=0))
    return dict(fn=fn,power=n,seed=seed,value=np.mean(vec,axis=0).tolist(),half=np.mean(vec[:max(1,len(vec)//2)],axis=0).tolist(),peak=peak.tolist())

def scan(f,n,k,seed):
    t=time.monotonic();rows=[]
    with (root/('data/v6sing_'+f+'.jsonl')).open('w') as stream:
        for i in range(k):
            r=block(f,seed+i,n)
            print(json.dumps(r),file=stream,flush=True)
            rows.append(r['value'])
            print(f,i+1,round(time.monotonic()-t,2),np.mean(rows,0)[[2,3,7,11]],np.std(rows,0)[[2,3,7,11]]/max(1,i)**.5,flush=True)

if __name__=='__main__':
    if sys.argv[1]=='build':build()
    else:scan(sys.argv[1],*map(int,sys.argv[2:]))
