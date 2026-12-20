"""Identical crossed-current interference, coefficients (FFF, FFA, FAA).
Born, dz, (alpha_s/(2*pi))^3.  This module computes only the exchange
part of H5 after the v20ang integrated subtraction. See v20ident.md.
"""
import numpy as np
from v20ident_transfer import matching,hard,hard_series,moments,colours,angular
from v20ident_build import evaluate,evaluate_legacy
from pathlib import Path
from functools import lru_cache
import json,argparse
root=Path(__file__).resolve().parents[1]
DEFAULT=140

def chart(x):
    y=x.copy()
    w=np.ones(len(x))
    for i,p in [(0,1.65),(2,1.6)]:
        a=(1-x[:,i])**p
        w*=p*a/(1-x[:,i]);y[:,i]=1-a
    a=x[:,4]
    v=a**1.3/(a**1.3+(1-a)**1.3)
    w*=1.3*v*(1-v)/(a*(1-a));y[:,4]=v
    return y,w

def local(x,z=.5,mode=DEFAULT,wide=False,rescue=True,*,legacy=False):
    y,w=chart(np.asarray(x,dtype=float))
    def sample(pts,weights,ext):
        v=evaluate(pts,z,ext,mode,legacy=legacy)
        f=weights*(v[:,0]-v[:,2]-v[:,4])
        g=weights*(v[:,1]-v[:,3])
        return colours(f,g).T
    q=sample(y,w,wide)
    if rescue and not wide:
        a=np.min(np.minimum(y,1-y),axis=1)
        b=(4*y[:,6])%1
        test=(a<2e-5)|(b<2e-4)|(np.max(abs(q),axis=1)>8000)|~np.isfinite(q).all(1)
        if np.any(test):q[test]=sample(y[test],w[test],True)
    if not np.isfinite(q).all():raise FloatingPointError('nonfinite evaluation, increase precision')
    return q

def halton(i,j):
    ids=np.arange(i,j,dtype=np.int64)
    ans=np.empty((len(ids),8))
    for k,p in enumerate((2,3,5,7,11,13,17,19)):
        y=ids.copy();a=np.zeros(len(ids));base=1.
        while y.any():
            y,q=np.divmod(y,p);base/=p;a+=base*q
        ans[:,k]=a
    return ans

def lower(x,z,mode):
    # Direct samples for the same single series. No quadrature order parameter.
    v=x[:,:3]
    y=v*v/(v*v+(1-v)**2)
    j=2*y*(1-y)/(v*(1-v))
    m,t,u=y.T
    d=1-z*(1-m)*t
    a=(1-m)*t;b=(1-m)*(1-t)/d
    w=np.prod(j,axis=1)*(1-m)*(a*b)**2/d
    four=(np.array([angular(z,*line) for line in y])*w[:,None])
    return four@matrix(mode)

@lru_cache(None)
def matrix(mode):
    return np.array([sum(matching(e[:4],e[4:],mode)) for e in np.eye(6)[:4]])

def partial(z,n,mode=DEFAULT,wide=False,part=0,parts=1,*,legacy=False):
    """Clipped Halton partial sum as specified in the derivation."""
    if not (0<z<1 and 1<=n<=30 and 0<=part<parts):raise ValueError('invalid z, n or shard')
    count=2**n
    i=1+count*part//parts;end=1+count*(part+1)//parts
    out=np.zeros(3,dtype=np.longdouble)
    bound=2**(19+n/16)
    while i<end:
        j=min(i+512,end);x=halton(i,j)
        f=local(x,z,mode,wide,legacy=legacy)+lower(x,z,mode)
        out+=np.sum(np.clip(f,-bound,bound),axis=0,dtype=np.longdouble)
        i=j
    length=int(np.ceil((18+n)*np.log(2)/(-np.log(z))))
    T=matching(np.zeros(4),hard_series(z,length),mode)[1]
    return (out/count).astype(float)+T/parts

def replicates(z,mode,seeds,n,wide=False,*,legacy=False):
    from scipy.stats import qmc
    out=[]
    for seed in seeds:
        x=qmc.Sobol(8,scramble=True,seed=seed).random_base2(n)
        v=local(x,z,mode,wide,legacy=legacy)
        out.append([v[:2**j].mean(axis=0,dtype=np.longdouble).astype(float).tolist()
                    for j in range(n-2,n+1)])
        print('z, mode, seed, local, maximum',z,mode,seed,out[-1][-1],np.max(abs(v)),flush=True)
    return np.array(out)

def diagnostics(z,mode,seeds,n,wide=False,nt=16,*,legacy=False):
    U=moments(z,nt,power=4);V=hard(z,24)
    L=replicates(z,mode,seeds,n,wide,legacy=legacy)
    E4,E3=matching(U,V,mode)
    return dict(z=z,mode=mode,wide=wide,seeds=seeds,powers=[n-2,n-1,n],radial_transport=not legacy,
                moment_grid=[nt,4],E4_moments=U.tolist(),LO_moments=V.tolist(),
                transfer4=E4.tolist(),transfer3=E3.tolist(),
                local_replicates=L.tolist(),local_means=L.mean(0).tolist(),
                total_means=(L.mean(0)+E4+E3).tolist(),
                shift_scatter_over_sqrt_count=(L.std(0,ddof=1)/len(L)**.5).tolist(),
                note="Uncertified diagnostic. Scatter does not bound tails or bias.")

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--z',type=float,default=.5)
    p.add_argument('--mode',type=int,default=DEFAULT)
    p.add_argument('--n',type=int,default=12)
    p.add_argument('--seeds',type=int,nargs='+',default=[1701,1711,1721,1731])
    p.add_argument('--series',action='store_true')
    p.add_argument('--wide',action='store_true')
    p.add_argument('--legacy',action='store_true',help='Reproduce historical tables without radial transport')
    p.add_argument('--save')
    a=p.parse_args()
    if a.series:print(partial(a.z,a.n,a.mode,a.wide,legacy=a.legacy))
    else:
        report=diagnostics(a.z,a.mode,a.seeds,a.n,a.wide,legacy=a.legacy)
        print('means',report['total_means'],'scatter',report['shift_scatter_over_sqrt_count'])
        if a.save:
            name=root/'results'/(('v20ident_'if a.legacy else 'v20ident_corrected_')+a.save+'.json')
            name.write_text(json.dumps(report,indent=2)+'\n',encoding='utf8')

