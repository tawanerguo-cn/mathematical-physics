from v7a_build import ROOT,WORK
import numpy as np, ctypes as ct, sys,time
from scipy.stats import qmc
def sample(mode,seed,power,cut=1e-10):
    lib=ct.CDLL(str(WORK/('a'+str(mode%100)+['','_tail','_soft'][mode//100]+'.so')))
    x=qmc.Sobol(d=9,seed=seed).random_base2(power)
    y=np.zeros((len(x),12))
    lib.run(len(x),ct.c_void_p(x.ctypes.data),ct.c_void_p(y.ctypes.data),ct.c_double(cut))
    return y
def scan(mode,start,count,power):
    data=[]
    for seed in range(start,start+count):
        t=time.monotonic()
        y=sample(mode,seed,power)
        w=y[:,2]/len(y)
        ok=np.isfinite(w)
        m=y[:,0]
        levels=np.arange(2,11)
        v=np.array([w[m>10.**-k].sum() for k in levels])
        data.append(v)
        print(seed,round(time.monotonic()-t,2),'vol',round(y[:,1].mean(),7),'bad',sum(~ok),'val',v.round(2),'avg',np.mean(data,axis=0).round(2),'sd',(np.std(data,axis=0)/max(1,len(data)-1)**.5).round(2),'peak',abs(w).max().round(2),flush=True)
        np.save(WORK/f'y{mode}_{seed}_{power}.npy',y)
if __name__=='__main__':scan(*map(int,sys.argv[1:]))
