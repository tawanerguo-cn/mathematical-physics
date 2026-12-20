"""Assemble H5-B on a common set of angular charts. All arrays have five nonsinglet rows."""
from v20angcv import read,root,w
from v20angpairq import np,raw,sweep
from v20angpairroot import fixed
import json
def unit(z,node,orientation=1):
    """Paired finite density on a 5-cube (6-cube for C). Angles are post-measurement."""
    C=z=='C'
    x=node.T
    if x.shape[0]!=5+int(C):raise ValueError('wrong number of axes')
    q=x[2:];a=q/(1-q)
    g=np.prod(1/(q*(1-q)),axis=0)
    E=np.ones((5,len(g)))
    E[1:1+len(a)]=a
    c=np.cos(np.pi*x[0])
    result=np.zeros((len(g),5,2))
    t=x[1]**2
    for p in (1,0,3):
        def f(T):
            if C:return raw(p,E,T,c)
            return fixed(p,E,T,c,z,orientation)
        m=1 if p==1 else 2
        A=f(t)-f(t*0)
        A[:,:,1]+=m*np.log(t)[:,None]*A[:,:,0]
        B=f(1+x[1])
        B[:,:,1]+=m*np.log1p(x[1])[:,None]*B[:,:,0]
        result+=(2 if p==1 else 1)*(A*(2/x[1])[:,None,None]+B/(1+x[1])[:,None,None])
    return result*g[:,None,None]
def block(z,n,orientation=1):
    """Diagnostic direct truncation. No claim that low n gives a stable differential density."""
    from v20angseries import halton
    if not 0<n<49:raise ValueError('node precision')
    total=np.zeros((5,2),dtype=np.longdouble)
    N=2**n;d=5+(z=='C')
    for i in range(1,N+1,128):
        x=halton(i,min(i+128,N+1))[:,:d]
        total+=unit(z,x,orientation).sum(0,dtype=np.longdouble)
    return np.array(total/N,float)
def weighted_block(z,n,power=0):
    """Windowed deterministic 6D sum before point reconstruction. At z=1/2 use power=2*m for K_m."""
    from v20angseries import halton
    if z!='C' and (not 0<float(z)<1 or min(float(z),1-float(z))*power<1):
        raise ValueError('window must vanish at least linearly on both boundaries')
    if not 0<n<49:raise ValueError('node precision')
    N=2**n;delta=2.**(-3-np.sqrt(n+1))
    ans=np.zeros((5,2),dtype=np.longdouble)
    for start in range(1,N+1,128):
        x=halton(start,min(start+128,N+1))[:,:6]
        wt=np.prod(np.clip(np.minimum(x,1-x)/delta-1,0,1),axis=1)
        for p in (1,0,3):
            for j in range(6):
                mask=wt>0
                if not np.any(mask):continue
                a=sweep(p,x[mask],j,z=z,power=power)
                b=a[:,:,:6].reshape((-1,5,3,2)).sum(2)
                ans+=np.einsum('n,nij->ij',wt[mask],b,dtype=np.longdouble)
    return np.asarray(ans/N,float)
def baseline(z,raw4=None,order=18):
    z=str(z)
    from v20angpairgpl_eval import known,pair_pole
    table=read("v20angpairgpl_check")
    key=z if z in table else next((k for k in table if k!='C' and float(k)==float(z)),None)
    if key is not None and raw4 is None:
        ref=read("v20angtri_assemble")["points"][key]
        return np.array(ref['pair_pole_by_difference']),np.array(table[key]['sum'])
    if raw4 is None:
        from v20four import raw as four
        raw4=four(z,order)[6:]
    return pair_pole(z),known(z,raw4)
def match(z,pair,control=0,**kw):
    """Return H5 - B. 'pair' has columns -1, 0 in b=-eps, without J2 or Qtri."""
    pole,shift=baseline(z,**kw)
    a=np.asarray(pair)
    return shift+a[...,1]+control*(a[...,0]-pole)
def summarize():
    data=read('v20angpairq_resolved')['results']
    pole,shift=baseline('C')
    j=2*np.array(read('v19extend')['points']['C']['values'],float)[:,:2]
    allq=np.array([v['total']for v in data])
    pair=allq[:,:,:6].reshape((-1,5,3,2)).sum(2)
    h=match('C',pair,control=17)
    def stats(x):
        return dict(mean=x.mean(0).tolist(),sample_sd=x.std(0,ddof=1).tolist(),replicas=x.tolist())
    return dict(scope="C weight on R* chart faces only. No 4D double difference B. SD is across 6 scrambles.",
                colors=['FFF','FFA','FAA','FFf','FAf'],control=17,
                pole_reference=pole.tolist(),analytic_shift=shift.tolist(),pair=stats(pair),
                endpoint_minus_twice_J=stats(allq[:,:,6:]-j),H5_minus_B=stats(h),
                SU3_nf5=dict(pole_reference=w@pole,pair_pole=stats(pair[:,:,0]@w),pair_finite=stats(pair[:,:,1]@w),
                  pair_controlled=stats((h-shift)@w),shift=w@shift,H5_minus_B=stats(h@w),
                  endpoint_minus_twice_J=stats(np.einsum('c,ncj->nj',w,allq[:,:,6:]-j))))
if __name__=='__main__':
    d=summarize()
    print(d['SU3_nf5']['H5_minus_B'])
    (root/'results/v20angpairmatch.json').write_text(json.dumps(d,indent=1)+'\n',encoding='utf8')

