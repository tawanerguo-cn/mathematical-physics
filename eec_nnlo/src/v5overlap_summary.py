"""Exact preselection volumes and numerical checks on the soft-gluon overlap."""
from v5join import R,raw,meanerr
from scipy.special import roots_legendre
import numpy as np,json
def vol(j,n=128):
    # d bounds do not depend on m except via v.
    g,w=roots_legendre(n);w=w/2
    x=(g+1)/2
    m=10.**(-j)*(.1+.9*x[:,None,None])
    g=x[None,:,None]
    L=-np.log(2*np.sqrt(m/.03));lam=.5*np.exp(-g*L)
    v=m/lam**2; b=np.sqrt(1-v)
    a=(1/.28-1)*v/2
    t0=a/(1+b)
    t=t0+(.1-t0)*x
    dlo=a/t
    dhi=np.minimum(1+b,(.12*(1+t)**2-v)/(2*t))
    dlo=np.maximum(dlo,(2*lam*(1+t)-1)/(2*t*lam**2))
    return np.einsum('ijk,i,j,k',8*lam**4*L*t*(.1-t0)*np.maximum(0.,dhi-dlo),w,w,w)*.9*10.**(-j)
def analyze():
    obj=dict(order=['I0','I1','I2','z.01','z.5','z.99','fraction','cut_volume','volume'],powers=[6,7])
    for name,ld,n in [('ld',1,24),('double',0,8)]:
        r=raw(f'overlap_161623_14_{ld}_0')
        assert len(r)==n
        y=np.array([t['mean'] for t in r])
        v,s=meanerr(y)
        obj[name]=dict(mean=v.tolist(),se=s.tolist(),max_error=max(t['err'] for t in r),
                      peak=(np.array([t['peak'] for t in r]).max(0)/n).tolist())
        if ld==1:base=y
        else:obj['precision_delta_mean']=(y-base[:len(r)]).mean(0).tolist()
    obj['volume_ref']={n:[vol(j,n) for j in (6,7)] for n in [60,120,192]}
    return obj
if __name__=='__main__':
    d=analyze()
    (R/'v5overlap.json').write_text(json.dumps(d,indent=1)+'\n')
    for k in ['mean','se','peak']:print(k,np.array(d['ld'][k]))
    print(d['volume_ref'],np.array(d['precision_delta_mean'])[:,0])
