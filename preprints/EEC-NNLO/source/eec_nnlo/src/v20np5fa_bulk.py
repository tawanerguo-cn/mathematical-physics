"""Remaining double angular differences. Store independent blocks with diagnostics."""
from v20np5fa_scan import density,load,counter,root,write,qmc
import sys,numpy as np,time
def angular(z,n=30,cap=4,ncounter=None,m=3,az=1):
    ct=counter(z)if ncounter is None else np.array(load('counter_%s_%s_%s_%s'%(z,ncounter,m,az))['sum'])
    return np.array(load('pair_%s_%d_%s_%s_%s'%(z,n,m,az,cap))['sum'])+ct
def modes(cap=3):
    shift={1:1024,2:3072,3:7168,4:256,5:768}[cap]
    return tuple(a+shift for a in (209,211,251))
def block(z,n,seed,cap=3,power=2.5,beta=(1,3,3),mode=None,long=False,tiny=1e-30,maps=None):
    X=qmc.Sobol(7,scramble=True,seed=seed).random_base2(n)
    t0=time.perf_counter()
    if mode is None:mode=modes(cap)
    fn=density
    if mode[0]&16384:
        from v20np5fa_order import density as fn
    if mode[0]&131072:
        from v20np5fa_flat import density as fn
    y=fn(z,X,modes=mode,power=power,beta=beta,long=long,tiny=tiny,**({}if maps is None else {'maps':maps}))
    assert np.isfinite(y).all()
    y0=y[:,:,4 if mode[0]&1024 else 12:]
    V=y0.sum((0,2))
    idx=[np.argmax(abs(V[:,k]))for k in range(2,5)]
    idx.append(np.argmax(abs(V[:,2:]@[162,18,1])))
    if z>.8:idx.append(np.argmax(abs(V[:,2:]@[288,24,1])))
    idx+=[np.argmax(abs(v))for v in np.concatenate((y[:,:,12:,4],y[:,:,4:12,4].sum(2,keepdims=True)),axis=2).transpose(0,2,1).reshape(-1,len(X))]
    vals=np.column_stack((V[:,2:],y[:,:,12:,4].transpose(1,0,2).reshape(len(X),-1),y[:,:,4:12,4].sum(2).T))
    return dict(z=z,n=n,seed=seed,cap=cap,power=power,beta=beta,mode=mode,long=long,tiny=tiny,maps=maps,
                elapsed=time.perf_counter()-t0,total=V.mean(0).tolist(),split=y.mean(1).tolist(),cov=np.cov(vals.T).tolist(),
                prefixes=[V[:len(V)//p].mean(0).tolist()for p in (2,4,8)],worst=X[idx].tolist(),peak=(vals[idx]/len(X)).tolist())
def scan(z,n,seed,reps,tag='initial',nang=30,ncounter=32,m=3,az=1,**kwargs):
    t=time.perf_counter();a=[]
    for i in range(reps):
        key='bulk_%s_%s_%d_%d'%(tag,z,n,seed+i)
        f=root/('results/v20np5fa_'+key+'.json')
        if f.exists():p=load(key)
        else:p=block(z,n,seed+i,**kwargs);write(key,p)
        for k,v in kwargs.items():
            if k in ('beta','mode'):assert list(p[k])==list(v),(k,v,p[k])
            else:assert p[k]==v,(k,v,p[k])
        a.append(p)
        cap=p['cap'] if p['cap']<=3 else p['cap']-3
        if p['mode'][0]&8192:
            assert cap==3
            cap=4
        offset=angular(z,nang,cap,ncounter,m,az)
        tot=np.array([v['total']for v in a])[:,2:]+offset[2:]
        mean=tot.mean(0);se=tot.std(0)/np.sqrt(max(1,i))
        shifted=tot@[162,18,1]
        q=tot@[288,24,1]
        print(key,'sec',round(time.perf_counter()-t,2),'LC',mean.round(3),'+-',se.round(3),
              'scale18',round(shifted.mean(),3),'+-',round(shifted.std()/np.sqrt(max(1,i)),3),
              'scale24',round(q.mean(),3),'+-',round(q.std()/np.sqrt(max(1,i)),3),
              'std',np.sqrt(np.diag(p['cov']))[:3].round(1),'peak',round(np.max(np.abs(np.array(p['peak'])[:,2])),1),
              'peak18',round(np.max(abs(np.array(p['peak'])[:,:3]@[162,18,1])),1),flush=True)
    return a
if __name__=='__main__':
    z,n,seed,reps,tag=sys.argv[1:6]
    scan(float(z),int(n),int(seed),int(reps),tag=tag,mode=tuple(i+8192 for i in modes()))
