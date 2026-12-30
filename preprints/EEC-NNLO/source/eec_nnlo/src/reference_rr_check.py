"""Cross-check generated traces against an independent spinor realization."""
import ctypes as ct
import time,json
import numpy as np
from scipy.stats import qmc
from reference_rr_run import ROOT,batch
from singlet_eik_rr import draw,estimator
from singlet_eik import recoiled,soft
from singlet_eik_tree import real,Gs

lib=ct.CDLL(str(ROOT/'build'/'reference_rr.so'))
def kernel(p,ld=False):
    p=np.ascontiguousarray(p,dtype=np.float64)
    assert p.shape[1:]==(5,4)
    val=np.empty(len(p))
    f=lib.real_batch_ld if ld else lib.real_batch
    f.argtypes=[ct.c_int,ct.c_void_p,ct.c_void_p]
    f.restype=None
    f(len(p),p.ctypes.data,val.ctypes.data)
    return val

def worst(a,b):
    return float(np.max(abs(a-b)/(1+abs(b))))

def check():
    rng=np.random.default_rng(9)
    v=rng.uniform(.08,.92,(24,8))
    p=np.array([recoiled(q,x,n) for q,j,x,n,w in map(draw,v)])
    exact=np.array([real(a) for a in p])
    f=kernel(p)
    fl=kernel(p,True)
    pp=np.array([kernel(p[:,i,:],True) for i in
                [[1,0,2,3,4],[0,1,3,2,4],[2,3,0,1,4]]])
    low=np.array([estimator(a) for a in v])
    full=batch(v,ld=True)
    meta=dict(points=24,seed=9,metric='max |a-b|/(1+|b|)',
              real_fp64_vs_spinor=worst(f,exact),real_ld_vs_spinor=worst(fl,exact),
              real_ld_permutations=worst(pp,fl),
              estimator_ld_vs_spinor=worst(full[:,:3],low),
              beta_partition=worst(full[:,3:].mean(axis=1),full[:,2]))
    phases=[]
    for y,j,x,n,t in map(draw,v[:3]):
        for g in (1.e-3,1.e-5,1.e-7):
            event=recoiled(y,g,n)
            val=kernel(event[None,...],True)[0]
            phases.append(float(val/(soft(event)*Gs(y))-1))
    meta['soft_residual_x_1e_3_5_7']=phases
    pts=np.tile(p,(4096,1,1))
    for ld in (False,True):
        start=time.perf_counter()
        kernel(pts,ld)
        meta['batch_us_ld' if ld else 'batch_us_double']=1e6*(time.perf_counter()-start)/len(pts)
    pts=qmc.Sobol(8,scramble=True,bits=52,seed=71129).random_base2(15)
    ld=batch(pts,ld=True)
    dp=batch(pts)
    meta['points_precision_check']=len(pts)
    meta['max_abs_mean_shift_ld_dp']=float(np.max(abs((dp-ld).mean(axis=0))))
    meta['max_abs_shift_ld_dp']=float(np.max(abs(dp-ld)))
    meta['beta_partition_RQMC']=worst(ld[:,3:].mean(axis=1),ld[:,2])
    print(json.dumps(meta,indent=2))
    assert max(meta[k] for k in ('real_ld_vs_spinor','real_ld_permutations','estimator_ld_vs_spinor'))<1e-7
    assert max(map(abs,phases[2::3]))<1e-4
    (ROOT/'results'/'reference_rr_checks.json').write_text(json.dumps(meta,indent=2)+'\n')

if __name__=='__main__':check()
