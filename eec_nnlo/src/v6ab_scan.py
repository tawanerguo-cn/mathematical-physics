"""Nested-cut randomized Sobol replicates for both A and B layers."""
from v6ab_build import WORK,ROOT
import numpy as np
from scipy.stats import qmc
import ctypes as ct
import json,sys,time
from functools import lru_cache
@lru_cache(None)
def kernel(n,precision):
    lib=ct.CDLL(str(WORK/f'k{n}_{precision}.so'))
    lib.scan.argtypes=[ct.c_int,ct.c_int,ct.c_double,ct.c_void_p,ct.c_void_p]
    return lib
def trial(n,precision,x,cut):
    y=np.zeros((len(x),24))
    bad=kernel(n%10,precision).scan(n,len(x),cut,x.ctypes.data,y.ctypes.data)
    if bad or not np.isfinite(y).all():raise ValueError((bad,n,x[~np.isfinite(y).all(1)][:2]))
    return y

def run(n,precision,power,start,count,mincut=6):
    if n==15:assert mincut==6
    cuts=[1.e-7] if n in (24,25) else [10.**(-j) for j in range(mincut,2,-1)]
    path=WORK/f'{n}_{precision}_{power}_{start}.jsonl'
    tot=[]
    with path.open('w') as fo:
        for seed in range(start,start+count):
            t=time.monotonic()
            engine=qmc.Sobol(3*(n%10)-6,seed=seed)
            N=2**power
            k=len(cuts)
            sums=np.zeros((k,21))
            sq=np.zeros_like(sums);peak=np.zeros_like(sums)
            phase=0; flags=0
            for i in range(0,N,4096):
                x=engine.random(min(N-i,4096))
                y=trial(n,precision,x,cuts[0])
                phase+=y[:,0].sum()
                flags+=int(y[:,-1].sum())
                for j,cut in enumerate(cuts):
                    r=y[y[:,1]>=cut,2:-1]
                    sums[j]+=r.sum(0)
                    sq[j]+=(r*r).sum(0)
                    if len(r):peak[j]=np.maximum(peak[j],np.max(abs(r),axis=0))
            item=dict(n=n,seed=seed,power=power,cut=cuts,precision=precision,flags=flags,
                phase=phase/N,mean=(sums/N).tolist(),rms=(np.sqrt(sq)/N).tolist(),
                peak=(peak/N).tolist(),seconds=time.monotonic()-t)
            fo.write(json.dumps(item)+'\n');fo.flush()
            tot.append((sums/N)[:,::10])
            print(n,seed,'time %.2f'%item['seconds'],'vol %.6g'%item['phase'],'flags',flags,
                  'I0',np.mean(tot,axis=0).round(4),'err',np.round(np.std(tot,axis=0)/max(seed-start,1)**.5,3),
                  'peak',np.round((peak/N)[:,::10],3),flush=True)
if __name__=='__main__':run(*map(int,sys.argv[1:]))
