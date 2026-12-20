"""Replay endpoint and high-leverage points with independent floating precision."""
from v20np5fa_bulk import root,np,modes,density,load
from v20np5fa_kernels import save
import sys,time
def rerun(z,n,first,count,tag='quad'):
    d=[load('bulk_%s_%s_%s_%s'%(tag,z,n,j))for j in range(first,first+count)]
    p=d[0]
    pts=np.unique(np.array([q['worst']for q in d]).reshape(-1,7),axis=0)
    X=np.concatenate((pts,np.random.default_rng(first+993).uniform(size=(64,7))))
    fn=density
    if p['mode'][0]&16384:
        from v20np5fa_order import density as fn
    if p['mode'][0]&131072:
        from v20np5fa_flat import density as fn
    rows={}
    for tiny,long in [(1e-30,False),(1e-40,True),(1e-24,True)]:
        y=fn(z,X,modes=p['mode'],power=p['power'],beta=p['beta'],long=long,tiny=tiny,
             **({}if p.get('maps')is None else {'maps':p['maps']}))
        U=y.sum((0,2))
        assert np.isfinite(U).all()
        if not long:ref=U
        else:
            delta=U-ref
            d18=delta[:,2:]@[162.,18.,1.]
            mag=np.abs(y[...,4]).sum((0,2))
            rows[str(tiny)]=dict(max_abs=np.max(abs(delta),axis=0).tolist(),
                max_abs_scale18=float(np.max(abs(d18))),max_ratio=float(np.max(abs(d18)/(1+mag))),
                max_point=X[np.argmax(abs(d18))].tolist(),
                largest_effect_if_single_point=float(np.max(abs(d18))/2**n))
    print('precision',z,len(X),rows,flush=True)
    save('precision_%s_%s_%d'%(tag,z,first),dict(z=z,n=n,first=first,count=count,tag=tag,
         options=dict(mode=p['mode'],power=p['power'],beta=p['beta']),worst_unique=len(pts),
         random_seed=first+993,random_count=64,comparisons=rows))
if __name__=='__main__':
    for arg in sys.argv[1:]:
        z,n,first,count,*tag=arg.split(',')
        rerun(float(z),int(n),int(first),int(count),*tag)
