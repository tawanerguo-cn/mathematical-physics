"""Independent QMC projections of singlet V0. No inferred unweighted first moment."""
from pathlib import Path
import numpy as np
import ctypes as ct,json
from scipy.stats import qmc
from concurrent.futures import ProcessPoolExecutor
ROOT=Path(__file__).resolve().parents[1]
R=ROOT/'results'
def block(arg):
    name,seed,n=arg
    m=8 if name=='RR' else 5
    p=qmc.Sobol(m,scramble=True,seed=seed,bits=52).random_base2(n)
    if m==8:
        lib=ct.CDLL(str(ROOT/'build/self.so'))
        fun=lib.rr_mom
        fun.argtypes=[ct.c_int,ct.c_void_p,ct.c_void_p,ct.c_int,ct.c_int]
        fun.restype=None
        out=np.empty((len(p),12))
        fun(len(p),p.ctypes.data,out.ctypes.data,3,1)
        assert np.max(abs(out[:,1]/2-out[:,5]))<1e-9
        return out[:,[1,3,4,5]].mean(axis=0)
    from singlet_rv_mc import four
    from singlet_rv import sym
    from singlet_box_mc import gluon_first,batch
    ans=[]
    for v in np.array_split(p,len(p)//1024):
        if name=='RV':
            P,j=four(v.T)
            t=j*sym(P)['matched']
        else:
            P,j=gluon_first(v.T)
            t=j*batch(P)
        w=np.sum(P[:,:,0]**2,axis=1)
        z=0
        for i in range(4):
            for k in range(i+1,4):z+=P[:,i,0]*P[:,k,0]-(P[:,i,1:]*P[:,k,1:]).sum(1)
        assert np.max(abs(z-.5))<1.e-10
        ans.append(np.array([t,w*t,(w-1/3)*t,z*t]).mean(axis=1))
    return np.mean(ans,axis=0)
def run():
    out={'columns':['inclusive','self','self_minus_inclusive_over_3','z_weighted']}
    means=[];errs=[]
    with ProcessPoolExecutor(3) as pool:
        for name,n,seed in [('RR',18,360902),('RV',15,70251),('box',16,831297)]:
            v=np.stack(list(pool.map(block,[(name,seed+i,n) for i in range(12)])))
            t=v.mean(axis=0);e=v.std(axis=0,ddof=1)/np.sqrt(len(v))
            assert np.isfinite(t).all()
            means.append(t);errs.append(e)
            print(name,t,e,flush=True)
            out[name]=dict(power=n,seed=seed,replicates=v.tolist(),mean=t.tolist(),se=e.tolist())
    a=sum(means);b=np.sqrt(np.sum(np.array(errs)**2,axis=0))
    inc=.10809791262263-.0431448816548448
    lower=-.3409829161670389655
    out['total']=dict(inclusive_45=a[0],JMS_45=inc,se=b[0],V0_45=a[1],V0_45_se=b[1],V0_direct=a[1]+lower,V0_se=b[1],
               V0_control_variate=a[2]+inc/3+lower,V0_control_se=b[2],
               convention='kappa stripped. 2+3 exact; 4+5 MC. Control variate uses the JMS inclusive sum of 4+5.')
    (R/'singlet_self.json').write_text(json.dumps(out,indent=2))
    print(out['total'])
if __name__=='__main__':run()
