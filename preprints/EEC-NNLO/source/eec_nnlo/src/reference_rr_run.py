"""Fast 8D RQMC integration of the five-parton singlet subtraction."""
from pathlib import Path
import argparse,json,ctypes as ct,time
import numpy as np
from scipy.stats import qmc

ROOT=Path(__file__).resolve().parents[1]
SO=ct.CDLL(str(ROOT/'build'/'reference_rr_mom.so'))
SO.rr_mom.argtypes=[ct.c_int,ct.c_void_p,ct.c_void_p,ct.c_int,ct.c_int]
SO.rr_mom.restype=None

def batch(v,variant=0,ld=False):
    v=np.ascontiguousarray(v,dtype=np.float64)
    assert v.ndim==2 and v.shape[1]==8 and np.all((0<v)&(v<1))
    out=np.empty((len(v),12))
    SO.rr_mom(len(v),v.ctypes.data,out.ctypes.data,variant,int(ld))
    if not np.isfinite(out).all():raise ArithmeticError('nonfinite phase point')
    return out

def run(power,shifts,seed,variant,ld,out):
    method=['x=t^2','x=t','x=t^(3/2)','x=t^2, r and s = sin^2(pi*u/2)'][variant]
    meta=dict(scope='5-body RR, soft counterevent removed; no integrated insertion. Divided by kappa. Columns are phase volume, inclusive (1), Cpar (6z(1-z)), and Cpar times 9*binom(8,k)*z^k*(1-z)^(8-k).',
              columns=['volume','RR_incl','RR_C']+[f'RR_beta{k}' for k in range(9)],
              seed0=seed,variant=variant,map=method,ld=ld,maxpower=power,replicates=shifts,
              generator='scipy.stats.qmc.Sobol(8,scramble=True,bits=52,seed=seed0+i)')
    times=time.perf_counter()
    means=[];maximum=[]
    for rep in range(shifts):
        sob=qmc.Sobol(8,scramble=True,bits=52,seed=seed+rep)
        block=min(15,power-3)
        rows=[];peak=np.zeros(12)
        for j in range(2**(power-block)):
            v=sob.random(2**block)
            a=batch(v,variant,ld)
            peak=np.maximum(peak,np.max(np.abs(a),axis=0))
            rows.append(a.mean(axis=0))
        means.append([np.mean(rows[:2**(l-block)],axis=0) for l in range(power-3,power+1)])
        maximum.append(peak.tolist())
        if rep==0: continue
        rows=np.array(means)
        stages=[]
        for i in range(4):
            val=rows[:,i]
            stages.append(dict(power=power-3+i,mean=val.mean(axis=0).tolist(),se=(val.std(axis=0,ddof=1)/np.sqrt(len(val))).tolist()))
        meta.update(completed=rep+1,per_seed=rows[:,-1].tolist(),stages=stages,peak=maximum)
        print(rep+1,'time',round(time.perf_counter()-times,2),'mean',stages[-1]['mean'][:3],'se',stages[-1]['se'][:3],'max',peak[:3],flush=True)
        path=ROOT/'results'/f'reference_rr_{out}.json'
        tmp=path.with_suffix('.tmp')
        tmp.write_text(json.dumps(meta,indent=2)+'\n');tmp.replace(path)
    return meta

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--power',type=int,default=15)
    p.add_argument('--shifts',type=int,default=8)
    p.add_argument('--seed',type=int,default=38281)
    p.add_argument('--variant',type=int,default=0,choices=[0,1,2,3])
    p.add_argument('--ld',action='store_true')
    p.add_argument('--out',default='trial')
    run(**vars(p.parse_args()))
