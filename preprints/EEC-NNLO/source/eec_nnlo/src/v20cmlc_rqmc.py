"""RQMC changes of variables for the direct C_T remainder."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(910)
from v20cmlc_soft import *
from functools import lru_cache
@lru_cache(None)
def ctrl():
    return np.array(load('v20cmlc_soft')['grids'][-1]['sum'])
def change(g,hard=1,ang=0,root=2.):
    x=g[:,:8].copy()
    J=np.ones(len(g))
    if hard:
        u=x[:,4]**root;v=x[:,5]**root
        # Six chambers of the projective energy simplex.
        E=np.stack((np.ones_like(u),u,u*v),1)
        p=np.array(list(permutations(range(3))))[(g[:,8]*6).astype(int)]
        B=np.take_along_axis(E,p,axis=1)
        z=np.sqrt(B[:,:2]/B[:,2,None])
        y=z/(1+z)
        J*=6*root**2/(x[:,4]*x[:,5])*np.prod(y*(1-y),1)/4
        x[:,4:6]=y
    if ang:
        for k in (2,3):
            if ang&1:
                t=x[:,k].copy()
                J*=1.4*(1-t)**.4
                x[:,k]=1-(1-t)**1.4
        if ang&2:
            t=4*np.pi*x[:,6]
            J*=1-.55*np.cos(t);x[:,6]-=.55*np.sin(t)/(4*np.pi)
    return x,J
def calc(n,seed,mode=36,hard=1,ang=0,root=1.,pr=2.3,px=2.4,tail=1.6,tag=None,tiny=1e-26,long=False):
    X=qmc.Sobol(9,scramble=True,seed=seed).random_base2(n)
    x,J=change(X,hard,ang,root)
    st=time.monotonic()
    y=density(x,mode=mode,pr=pr,px=px,tail=tail,tiny=tiny,extended=long)*J[:,None,None]
    assert np.isfinite(y).all()
    w=y.sum(1);u=w[:,3:]
    control=np.zeros(5)
    if mode&32:control[3:]=ctrl()
    q=base()+control
    allsum=q+w.mean(0)
    V=np.array([w@mult(d) for d in (0,8,12,16,20)])
    cov=np.cov(u.T)
    d=-cov[0,1]/cov[0,0]
    idx=np.unique(np.r_[abs(V).argmax(1),abs(u).argmax(0),abs(y[:,:,4]).argmax(0)])
    obs=dict(tag=tag,n=n,seed=seed,mode=mode,hard=hard,ang=ang,root=root,pr=pr,px=px,tail=tail,tiny=tiny,long=long,
             seconds=time.monotonic()-st,uncorrected=w.mean(0).tolist(),split=y.mean(0).tolist(),control=control.tolist(),cov=cov.tolist(),
             main=allsum.tolist(),prefixes=[w[:len(w)//j].mean(0).tolist()for j in [2,4,8]],
             peak=(w[idx]/len(w)).tolist(),indices=idx.tolist(),points=X[idx].tolist())
    print('seed',seed,'style',mode,hard,ang,root,pr,px,tail,'sec',round(obs['seconds'],2),
          '1/nu,raw',allsum[3:].round(1),'opt',round(d,1),'sd',V.std(1).round(),
          'peak',np.max(abs(V),1).round()/len(w),'d16',round(allsum@mult(16),2),flush=True)
    if tag:save(f'{tag}_{seed}',obs)
    return obs
if __name__=='__main__':
    for arg in sys.argv[1:]:
        name,n,first,count,*p=arg.split(',')
        for j in range(int(count)):
            calc(int(n),int(first)+j,*map(int,p[:3]),*map(float,p[3:]),tag=name)

