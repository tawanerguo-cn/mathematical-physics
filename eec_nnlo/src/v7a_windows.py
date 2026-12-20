"""Joint low-cut shell for all nine h=1 windows and I0."""
from v7a_scan import WORK,ROOT,qmc,ct,np
import json,sys,time
def measure(mode,x,group=2):
    lib=ct.CDLL(str(WORK/(('b' if group>=3 else 'w')+str(mode)+['','_tail','_soft'][group%3]+'.so')))
    y=np.zeros((len(x),12))
    lib.runw(len(x),ct.c_void_p(x.ctypes.data),ct.c_void_p(y.ctypes.data),ct.c_double(1e-10))
    return y
def draws(seed,pow2):
    return qmc.Sobol(d=9,seed=seed).random_base2(pow2)
def run(group,start,n,pow2):
    agg=[]
    for seed in range(start,start+n):
        t=time.monotonic()
        x=draws(seed,pow2)
        y=measure(8,x,group)
        np.save(WORK/f'windows_{group}_{seed}_{pow2}.npy',y)
        agg.append(y[:,2:].mean(0))
        print(seed,round(time.monotonic()-t,3),np.mean(agg,axis=0).round(3),(np.std(agg,axis=0)/max(len(agg)-1,1)**.5).round(3),flush=True)
if __name__=='__main__':run(*map(int,sys.argv[1:]))
