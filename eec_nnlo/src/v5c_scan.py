"""Randomized Sobol dipole scan of the C layer first moment."""
from pathlib import Path
import sys,time,ctypes as ct,json,csv
from functools import lru_cache
import numpy as np
from scipy.stats import qmc
ROOT=Path(__file__).resolve().parents[1]
WORK=ROOT/'build/v5c'
@lru_cache(None)
def kernel(precision):
    lib=ct.CDLL(str(WORK/(precision+'.so')))
    lib.scan.argtypes=[ct.c_int,ct.c_int,ct.c_double,ct.c_void_p,ct.c_void_p]
    return lib
def trial(n,precision,x,cut):
    y=np.zeros((len(x),10))
    bad=kernel(precision).scan(n,len(x),cut,x.ctypes.data,y.ctypes.data)
    if bad or not np.isfinite(y).all():raise ValueError((bad,n,x[~np.isfinite(y).all(1)][:2]))
    return y

def block(n,precision,seed,power,cuts):
    T=time.monotonic()
    engine=qmc.Sobol(3*(n%10)-6,seed=seed)
    N=2**power
    k=len(cuts)
    sums=np.zeros((k,6))
    sq=np.zeros_like(sums);peak=np.zeros_like(sums)
    phase=0
    for i in range(0,N,8192):
        x=engine.random(min(N-i,8192))
        y=trial(n,precision,x,cuts[0])
        phase+=y[:,0].sum()
        g,q=y[:,2],y[:,3]
        z=np.column_stack([g,q,g+q,y[:,8],y[:,9],y[:,9]-q])
        for j,cut in enumerate(cuts):
            r=z[y[:,1]>=cut]
            sums[j]+=r.sum(0)
            sq[j]+=(r*r).sum(0)
            peak[j]=np.maximum(peak[j],np.max(abs(r),axis=0))
    return dict(n=n,seed=seed,power=power,cut=cuts,precision=precision,
                phase=phase/N,mean=(sums/N).tolist(),rms=(np.sqrt(sq)/N).tolist(),
                peak=(peak/N).tolist(),seconds=time.monotonic()-T)
def run(n,precision,power,start,count,mincut=6):
    cuts=[10.**(-j) for j in range(mincut,2,-1)]
    values=[]
    path=WORK/f'{n}_{precision}_{power}_{start}.jsonl'
    with path.open('w') as f:
        for i in range(count):
            item=block(n,precision,start+i,power,cuts)
            f.write(json.dumps(item)+'\n');f.flush()
            values.append(item['mean'])
            print(n,start+i,'time %.2f'%item['seconds'],'vol %.5g'%item['phase'],
                  'I0',np.mean(values,axis=0)[:,2].round(4),'err',np.round(np.std(values,axis=0)[:,2]/max(i,1)**.5,4),
                  'g q oldQ',np.round(np.mean(values,axis=0)[0,[0,1,4]],5),
                  'peak',np.round(np.array(item['peak'])[:,2],4),flush=True)
if __name__=='__main__':
    run(int(sys.argv[1]),sys.argv[2],*map(int,sys.argv[3:]))
