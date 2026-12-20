"""Four-body integral for RV(S, two quark lines) plus the integrated soft counterterm.
This calculator uses dPi4 = d(x1) d(x2) du dOmega/(4pi) in the Q=1 frame.
"""
import numpy as np
from scipy.stats import qmc
from pathlib import Path
import sys,time,json
import singlet_rv as rv
from concurrent.futures import ProcessPoolExecutor
ROOT=Path(__file__).resolve().parents[1]
def four(v,z=None):
    t,y=v[:2]
    if z is None:
        width=np.minimum(t*y,(1-t)*(1-y))
        m=np.maximum(0,1-t-y)+v[2]*width
        z=1-(1-v[2])*width/(t*y)
        jac=width
    else:
        upper=(1-t)/(1-z*t)
        y=y*upper
        m=1-t-y+z*t*y
        jac=upper*(t*y)**2/2
    a,b=v[-2:]
    def vec(*args):return np.stack(args,axis=-1)
    E=np.ones_like(t)
    p1=vec(t,0*t,0*t,t)/2
    p2=vec(y,2*y*np.sqrt(z*(1-z)),0*y,y*(1-2*z))/2
    k=np.array([1.,0.,0.,0.])-p1-p2
    vxy=2*np.sqrt(a*(1-a))
    n=vec(vxy*np.cos(2*np.pi*b),vxy*np.sin(2*np.pi*b),2*a-1)
    U=np.sqrt(m)
    r=(k[:,1:]*n).sum(axis=1)
    p3=np.column_stack([k[:,0]+r,n*U[:,None]+k[:,1:]*(1+r/(U+k[:,0]))[:,None]])/2
    return np.stack([p1,p2,p3,k-p3],axis=1),jac
def integrand(v,z=None):
    p,j=four(v,z)
    h=rv.sym(p)
    if z is not None:
        g=rv.sym(p[:,[0,2,1,3]])
        return j[:,None]*np.column_stack([2*h["matched"],4*g["matched"],-2*h["pole"]-4*g["pole"]])
    weight=0
    for i in range(4):
        for k in range(i+1,4):
            x,y=p[:,i],p[:,k]
            s=2*(x[:,0]*y[:,0]-(x[:,1:]*y[:,1:]).sum(axis=1))
            weight+=3*s*(1-s/(4*x[:,0]*y[:,0]))
    w=h['matched']
    return j[:,None]*np.column_stack([np.ones_like(w),-h['pole'],w,weight*w,h['F'],h['integrated4D']])
def once(pair):
    seed,n,z=pair
    seq=qmc.Sobol(5 if z is None else 4,scramble=True,seed=seed).random_base2(n)
    vals=np.concatenate([integrand(s.T,z) for s in np.array_split(seq,max(1,2**(n-10)))])
    if not np.isfinite(vals).all():raise ArithmeticError("invalid phase point")
    return np.stack([vals[:2**k].mean(axis=0) for k in range(n-2,n+1)]+[np.max(abs(vals),axis=0)])
def run(n=12,count=8,angles=False,workers=2):
    start=time.time()
    out={'maxpower':n,'replicates':count,'seed0':42185,'scheme':'stripped kappa, Q^2=1, mapped RR counterterm plus RV, no finite RR',
      'columns':(['same_line','cross_line','RR_pole'] if angles else ['volume','RR_pole','inclusive_matched','Cpar_matched','F_only','soft_d4_only']),'evaluations':{}}
    with ProcessPoolExecutor(workers) as pool:
        for z in ([float(z) for z in (ROOT/'data/nine_z.txt').read_text().split()] if angles else [None]):
            res=np.stack(list(pool.map(once,[(42185+i,n,z) for i in range(count)])))
            rows=[]
            for l in range(3):
                a=res[:,l,:]
                if angles:a=np.column_stack([a,a[:,0]+a[:,1]])
                rows.append(dict(power=n-2+l,mean=a.mean(axis=0).tolist(),se=(a.std(axis=0,ddof=1)/np.sqrt(count)).tolist()))
            if angles and 'total' not in out['columns']:out['columns'].append('total')
            out['evaluations'][str(z)]={'stages':rows,'per_seed':res[:,-2,:].tolist(),'max_abs':res[:,-1,:].max(axis=0).tolist()}
            print(z,rows[-1],time.time()-start,flush=True)
            file='singlet_rv_angles.json' if angles else 'singlet_rv_moments.json'
            (ROOT/'results'/file).write_text(json.dumps(out,indent=2))
if __name__=='__main__':run(int(sys.argv[1]),int(sys.argv[2]),len(sys.argv)>3)
