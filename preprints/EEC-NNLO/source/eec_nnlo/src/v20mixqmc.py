"""Integrated photon-AP subtraction and scrambled Sobol evaluation."""
from v20mixreal import *
from v20pure import read,mul,cauchy
def addback(G):
    I=lambda k:cauchy(lambda v:[v*(1/(v+k)-1/(v+k+1)+1/(2*(v+k+2)))])[0]
    return 2*mul(mul(I(0),I(0)-I(1)),G)
def one(z,n,seed,mode=3,power=2.5,angle=0,tiny=1e-30,charts=range(8),long=False):
    x=qmc.Sobol(7,scramble=True,seed=seed).random_base2(n)
    x[x==0]=2.**-31
    p=x[:,4].copy()
    x[:,4]=np.minimum(np.nextafter(1.,0.),1-p**3)
    jac=3*p*p
    if angle:
        h=np.pi*x[:,6]
        x[:,6]=.25*(1-np.cos(h))
        jac*=.5*np.pi*np.sin(h)
    d=[];top=[]
    for i in charts:
        a=evaluate(z,i,x,tiny=tiny,power=power,mode=mode,split=True,long=long)
        bad=~np.isfinite(a).all(axis=(1,2))
        if np.any(bad):
            idx=np.flatnonzero(bad)
            print('precision fallback',z,i,seed,len(idx),idx[0],x[idx[0]],flush=True)
            assert not long
            a[bad]=evaluate(z,i,x[bad],tiny=tiny,power=power,mode=mode,split=True,long=True)
        a*=jac[:,None,None]
        assert np.isfinite(a).all()
        d.append(a.mean(0));top.append(np.abs(a.sum(1)).max(0)/len(a))
    return np.array(d),np.array(top)
def run(n=14,count=4,seed=1601,z=.5,checkpoint=False,**kw):
    t=time.perf_counter()
    partial=[]
    for j in range(count):
        file=BUILD/f'cache_{z}_{n}_{seed+j}.json'
        cfg=dict(options=kw,n=n,z=z,seed=seed+j)
        if checkpoint and file.is_file():
            obj=json.loads(file.read_text(encoding='utf8'))
            assert obj['cfg']==cfg
            q=tuple(map(np.array,obj['values']))
        else:
            q=one(z,n,seed+j,**kw)
            if checkpoint:
                payload=dict(cfg=cfg,values=[x.tolist()for x in q])
                file.write_text(json.dumps(payload,allow_nan=False),encoding='utf8')
        partial.append(q)
        print('replica',j+1,n,z,seed+j,round(time.perf_counter()-t,1),q[0].sum((0,1)),flush=True)
    v,h=zip(*partial)
    v=np.array(v)
    u=v.sum(2)
    center=u.mean(0);se=u.std(0,ddof=1)/np.sqrt(count)
    s=(v.std(0,ddof=1)/np.sqrt(count))[:,:,-1]
    print('center',center,'sem',se,'split',s.round(2),flush=True)
    print('sum',center.sum(0),'sem',u.sum(1).std(0,ddof=1)/np.sqrt(count),'sec',time.perf_counter()-t,flush=True)
    return dict(z=z,n=n,count=count,seed=seed,options=kw,center=center.tolist(),sem=se.tolist(),
                biggest=np.max(h,0).tolist(),replicas=v.tolist())
if __name__=='__main__':
    n,k,r,m,a=map(int,sys.argv[1:6])
    kw=dict(power=float(sys.argv[6]),mode=m,angle=a)
    if m&8:kw['charts']=[0,1,2,3,4,8,9]
    if m&16:kw['charts']=[0,1,2,3,4,10,11,7]
    for z in (list(map(float,sys.argv[7:]))or[.5]):
        out=run(n,k,r,z=z,checkpoint=True,**kw)
        suffix=f'_{z}'if z!=.5 else''
        (ROOT/f'results/v20mixqmc{suffix}_{n}_{r}.json').write_text(json.dumps(out,allow_nan=False)+'\n',encoding='utf8')
