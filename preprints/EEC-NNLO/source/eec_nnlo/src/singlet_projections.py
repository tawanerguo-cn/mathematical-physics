"""Independent integration of the two 4-particle RV kernels on a common phase-space map."""
from pathlib import Path
import json, numpy as np, time
from scipy.stats import qmc
from math import comb
from singlet_rv_mc import four
from singlet_rv import sym
from singlet_box_mc import batch,gluon_first
from concurrent.futures import ProcessPoolExecutor
ROOT=Path(__file__).resolve().parents[1]
def calc(v,ch):
    if ch=='box':
        p,j=gluon_first(v)
        w=j*batch(p)
    else:
        p,j=four(v)
        w=j*sym(p)['matched']
    m=np.zeros((len(w),12))
    m[:,0]=j;m[:,1]=w
    for i in range(4):
        for k in range(i+1,4):
            a,b=p[:,i],p[:,k]
            s=2*(a[:,0]*b[:,0]-(a[:,1:]*b[:,1:]).sum(axis=1))
            z=s/(4*a[:,0]*b[:,0])
            f=w*(3*s*(1-z))
            m[:,2]+=f
            for n in range(9):m[:,3+n]+=f*9*comb(8,n)*z**n*(1-z)**(8-n)
    assert np.max(abs(m[:,3:].mean(1)-m[:,2])/np.maximum(1,abs(m[:,2])))<1e-10
    return m
def run(packed):
    seed,kind,n=packed
    seq=qmc.Sobol(5,scramble=True,seed=seed).random_base2(n)
    row=np.vstack([calc(s.T,kind) for s in np.array_split(seq,2**(n-10))])
    if not np.isfinite(row).all():raise ArithmeticError
    return row.mean(axis=0).tolist()
if __name__=='__main__':
    with ProcessPoolExecutor(3) as pool:
        for name,seed,n in [('rv',76268,15),('box',7068,15)]:
            start=time.time()
            values=list(pool.map(run,[(seed+i,name,n) for i in range(8)]))
            out=dict(scope=name,seed=seed,base2=n,blocks=values,mean=np.mean(values,axis=0).tolist(),
                     se=(np.std(values,axis=0,ddof=1)/np.sqrt(len(values))).tolist(),
                     columns=['volume','inclusive','C']+['C_beta'+str(i) for i in range(9)])
            (ROOT/'results'/('singlet_smooth_'+name+'.json')).write_text(json.dumps(out,indent=2))
            print(name,out['mean'][:3],out['se'][:3],time.time()-start,flush=True)
