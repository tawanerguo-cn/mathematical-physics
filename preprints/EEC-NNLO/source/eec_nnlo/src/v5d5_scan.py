"""Independent LMS+digital shift replicates, each shared across cutoffs and widths."""
from pathlib import Path
import ctypes as ct
import numpy as np
import time,json,sys
from scipy.stats import qmc
root=Path(__file__).resolve().parents[1]
lib=ct.CDLL(str(root/'build/v5d5/q.so'))
def ptr(a):
    assert a.dtype==np.float64 and a.flags.c_contiguous
    return ct.c_void_p(a.ctypes.data)

CUTS=np.array([1e-7,1e-6,1e-5,1e-4])
def sample(x,mode=3,cuts=CUTS):
    assert x.ndim==2 and x.shape[1]==9 and np.all((x>=0)&(x<1))
    assert cuts.ndim==1 and len(cuts)>0 and cuts[0]>=0 and np.all(np.diff(cuts)>0)
    r=np.zeros((len(x),32*len(cuts)+1))
    bad=lib.scan(len(x),ptr(x),ptr(r),mode,len(cuts),ptr(cuts))
    if bad or not np.isfinite(r).all():
        raise ArithmeticError((bad,x[np.where(~np.isfinite(r))[0][:4]]))
    return r
def job(args):
    seed,power,mode=args
    cuts=np.array([1e-8]) if mode==6 else CUTS
    engine=qmc.Sobol(9,seed=seed)
    n=2**power
    v=np.zeros(32*len(cuts)+1);v2=np.zeros_like(v);peak=np.zeros_like(v)
    pk=np.zeros((len(cuts),9));inds=np.arange(len(cuts))*32+13
    for block in range(2**max(0,power-14)):
        x=engine.random(min(n,16384));r=sample(x,mode,cuts)
        v+=r.sum(0);v2+=(r*r).sum(0)
        for j,k in enumerate(inds):
            i=np.argmax(abs(r[:,k]))
            if abs(r[i,k])>peak[k]:pk[j]=x[i]
        peak=np.maximum(peak,np.max(abs(r),axis=0))
    return dict(seed=seed,power=power,mode=mode,cuts=cuts.tolist(),avg=(v/n).tolist(),
                rms=(np.sqrt(v2)/n).tolist(),peak=(peak/n).tolist(),pk=pk.tolist())
def many(out,power,num,seed,mode,workers):
    from multiprocessing import Pool
    T=time.monotonic();vals=[]
    with Pool(int(workers)) as pool,open(root/out,'w') as f:
        for j in pool.imap(job,[(int(seed)+i,int(power),int(mode)) for i in range(int(num))]):
            f.write(json.dumps(j)+'\n');f.flush()
            vals.append(j['avg']);vv=np.array(vals)[:,[13,27] if int(mode)==6 else [13,45,77,27,59,91]]
            print('%d %.1f s'%(len(vals),time.monotonic()-T),vv.mean(0).round(4),(vv.std(0)/max(1,len(vals)-1)**.5).round(4),np.array(j['peak'])[[13,27] if int(mode)==6 else [13,45]].round(4),flush=True)
if __name__=='__main__':many(*sys.argv[1:])
