"""Finite endpoint changes of the fixed-angle identical-flavour projection."""
if __name__=='__main__':
    import v20rfseven_guard as guard
    guard.install(930)
    assert guard.keep
from v20cmex import kernel,ct,WORK,os,lru_cache,np,it,save,read,RESULTS,qmc,sys,time

ANGLES=(.01,.05,.1,.25,.5,.75,.9,.95,.99)


@lru_cache(None)
def func(p):
    kernel(p)
    dll=ct.CDLL(str(WORK/('v20cmex'+str(p)+('.dll'if os.name=='nt'else'.so'))))
    f=dll.cmex_shift
    f.restype=None;f.argtypes=[ct.c_int,ct.c_void_p,ct.c_double,ct.c_int,ct.c_void_p]
    return f


def raw_shift(x,z,mode=140,p=0):
    x=np.ascontiguousarray(x,dtype=float)
    assert x.ndim==2 and x.shape[1]==8+int(z<0)
    y=np.empty((len(x),3))
    func(p)(len(x),x.ctypes.data,z,mode,y.ctypes.data)
    return y


def shift(x,z,mode=140,p=0):
    a=raw_shift(x,z,mode,p)
    if p==0:
        use=(np.minimum(x,1-x).min(1)<3.e-5)|((x[:,6]*4)%1<2.e-4)|~np.isfinite(a).all(1)|(np.max(abs(a),1)>2.e4)
        if np.any(use):a[use]=raw_shift(x[use],z,mode,1)
    if p<2:
        risky=~np.isfinite(a).all(1)|(np.max(abs(a),1)>2.e7)
        if np.any(risky):a[risky]=raw_shift(x[risky],z,mode,2)
    if not np.isfinite(a).all():raise FloatingPointError('Nonfinite shifted angular residue')
    return a


def colours(v):
    return it.colours(v[...,0]+v[...,2],v[...,1]).transpose(tuple(range(1,v.ndim))+(0,))


def one(seed,n,mode=140):
    path=WORK/f'shift_{seed}_{n}_{mode}.json'
    if path.exists():return read(path)
    st=time.time()
    rng=qmc.Sobol(9,scramble=True,bits=50,seed=seed)
    sums=np.zeros((10,3),dtype=np.longdouble)
    high=np.zeros((10,3))
    prefix=[]
    for k in range(1<<(n-12)):
        x=rng.random(4096)
        for i,z in enumerate((*ANGLES,-1)):
            a=shift(x[:,:8]if z>0 else x,z,mode)
            sums[i]+=a.sum(0,dtype=np.longdouble)
            high[i]=np.maximum(high[i],np.max(abs(a),0))
        size=(k+1)*4096
        if size>=1<<(n-2)and size&(size-1)==0:prefix.append((sums/size).astype(float).tolist())
    out=dict(seed=seed,power=n,mode=mode,prefix=prefix,peak=high.tolist(),time=time.time()-st)
    save(path,out)
    print('shift',seed,n,mode,'C',np.round(colours(np.array(prefix[-1])[-1]),4),'t',round(out['time'],2),flush=True)
    return out


def olddata():
    file=RESULTS/'v20ninepure_exchange.json'
    raw=read(file)['points']
    co=np.zeros((27,27))
    center=[]
    for i,z in enumerate(ANGLES):
        u=raw[str(z)]
        src=u['source']
        source=RESULTS/(src if src.endswith('.json')else f'v20ninepure_{z}_{src}.json')
        v=read(source)
        assert not v.get('radial_transport',False) and v.get('mode',140)==140,source
        x=np.array(v['local_replicates'if src.endswith('.json')else'local'])[:,-1,:]
        assert v['seeds']==u['seeds']
        center.append((v['seeds'],(x-x.mean(0))/np.sqrt(len(x)*(len(x)-1))))
    for i,(si,xi)in enumerate(center):
        for j,(sj,xj)in enumerate(center):
            if si==sj:co[3*i:3*i+3,3*j:3*j+3]=xi.T@xj
            else:assert not set(si)&set(sj)
        assert np.allclose(co[3*i:3*i+3,3*i:3*i+3],raw[str(ANGLES[i])]['covariance'])
    return raw,co


def report(seed,n,m,mode=140,release=False):
    rows=[one(seed+j,n,mode)for j in range(m)]
    z=np.array([w['prefix']for w in rows])
    col=colours(z)
    estimates=col.mean(0)
    cov=np.cov(col[:,-1,:].reshape(m,-1),rowvar=False)/m
    scope='H5 identical exchange only. Born, dz, a_s=alpha_s/(2*pi). Untrimmed boundary corrections.'
    out=dict(scope=scope,colors=['FFF','FFA','FAA'],angles=ANGLES,mode=mode,seed=seed,power=n,count=m,
          integration_columns=['soft_FFF','soft_FAA','triple_FFF'],replicas=rows,
          correction_covariance=cov.tolist(),ordering='Angle major, three colors each, then C moment.',
          correction_means=estimates.tolist(),C=estimates[-1,-1].tolist(),C_stderr=np.sqrt(cov.diagonal()[-3:]).tolist())
    fn=RESULTS/f'v20cmex_shift_{seed}_{n}_{m}_{mode}.json'
    save(fn,out)
    if release:
        assert mode==140
        old,K=olddata()
        assert all(set(range(seed,seed+m)).isdisjoint(v['seeds'])for v in old.values())
        V=K+cov[:27,:27]
        points={}
        for i,t in enumerate(ANGLES):
            a=old[str(t)]
            r=slice(i*3,i*3+3)
            total=estimates[-1,i]+a['total']
            points[str(t)]=dict(total=total.tolist(),stderr=np.sqrt(V.diagonal()[r]).tolist(),
                    covariance=V[r,r].tolist(),old=a['total'],old_stderr=a['stderr'],old_source=a['source'],
                    shift=estimates[-1,i].tolist(),shift_stderr=np.sqrt(cov.diagonal()[r]).tolist(),
                    shift_last_change=(estimates[-1,i]-estimates[-2,i]).tolist(),shift_parts=z[:,-1,i].mean(0).tolist())
            print(t,'shift',points[str(t)]['shift'],'total',total,'se',points[str(t)]['stderr'],flush=True)
        save(RESULTS/'v20cmex_nine.json',dict(scope=scope,angles=ANGLES,colors=out['colors'],points=points,
             source=fn.name,old_file='v20ninepure_exchange.json',shift_columns=out['integration_columns'],
             covariance=V.tolist(),old_covariance=K.tolist(),shift_covariance=cov[:27,:27].tolist(),
             ordering='Angle major, then FFF FFA FAA. Shared seeds kept within each source block. New shifts independent of legacy replicas.',
             warning='Scramble covariance only; no rigorous truncation or rare-event error bound.'))
    print('correction C',out['C'],out['C_stderr'],flush=True)
    return out


if __name__=='__main__':report(*map(int,sys.argv[1:]))
