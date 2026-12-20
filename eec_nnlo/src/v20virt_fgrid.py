"""Adaptive higher-precision checkpoints for the three flavours in the virtual four-leg kernel."""
from v20virt_faf import *
def box(z,part,X,Y,r,A):
    def geom(key):return angular_data(z,part,X,Y,r,A,key)
    L=np.log(X)[...,None]
    M=np.log(Y)[...,None]
    px=part<5;py=part<2 or part>=4
    sx=cy=co=ex=ey=eo=0
    if px:
        ell,f=geom('soft')
        sx=f(0)[...,3:]
        ex=ell[...,None]*sx/4
    if py:
        ell,f=geom('col')
        c=f(0)[...,3:]
        d=f(1)[...,3:]-c
        cy=c+M*d
        t=ell[...,None]/2
        ey=t*(c-t*d/2)
    if px and py:
        ell,f=geom('corner')
        co=f(0,0)[...,3:]
        ell=ell[...,None]
        eo=ell**2*co/16
        ex-=co*(ell+2*M)/4
        ey-=co*(ell+4*L)/2
    S,W=geom('hard')
    return S,W,-sx-cy+co+ex*X[...,None]+ey*Y[...,None]+eo*X[...,None]*Y[...,None]
def grids(z,part,n,m,ex):
    t,w=quadrature(n)
    P=[(t**p,p*t**(p-1)*w)for p in ex]
    if part in (2,3):
        xi=.5*(1+(1+np.sqrt(1-z))/np.sqrt(z))
        bend=np.arccos(-1/np.sqrt(1+xi*xi))/np.pi
        u,v=quadrature(m)
        P.append((np.pi*np.r_[u*bend,bend+(1-bend)*u],np.r_[v*bend,(1-bend)*v]))
    else:
        P.append((np.pi*(np.arange(2*m)+.5)/(2*m),np.ones(2*m)/(2*m)))
    arrays=np.meshgrid(*(u for u,v in P),indexing='ij')
    W=np.prod(np.meshgrid(*(v for u,v in P),indexing='ij'),axis=0)
    return arrays,W/arrays[0]/arrays[1]
def solve(z,n,m,ex=(1,1,1),cut=.02,repair=True,debug=False):
    from v20virt_gpl import evaluate
    ext=engine(False);quad=engine(True)
    ans=[];stats=[]
    for part in range(6):
        tic=time.perf_counter()
        arr,wt=grids(z,part,n,m,ex)
        S,W,ct=box(z,part,*arr)
        r=ext(S)[...,3:]
        H=wt[...,None]*(r*W[...,None]+ct)
        vals=np.sum(H,axis=-2)
        ref=np.sum(vals,axis=(0,1,2))
        top=np.max(abs(vals),axis=-1)
        peak=np.unravel_index(np.nanargmax(top),top.shape)
        bad=(~np.isfinite(top))|(top>max(0.01,cut*1000*(10/n)**3))
        nb=int(bad.sum())
        if repair and nb:
            if nb>100:raise RuntimeError((part,nb))
            H[bad]=wt[bad][...,None]*(quad(S[bad])[...,3:]*W[bad][...,None]+ct[bad])
        vals=np.sum(H,axis=-2)
        new=np.sum(vals,axis=(0,1,2))
        print(part,'time',round(time.perf_counter()-tic,1),'peak',np.round(top[peak],3),list(map(int,peak)),nb,'raw',ref,'final',new,flush=True)
        assert np.isfinite(new).all()
        ans.append(new)
        stats.append(dict(peak=float(top[peak]),index=list(map(int,peak)),nfix=nb,correction=[float(v)if np.isfinite(v)else None for v in new-ref]))
    ct=evaluate(z)[:,3:]
    final=np.sum(ans,axis=0)-np.sum(ct,axis=0)
    print(n,m,final,flush=True)
    return dict(z=z,n=n,m=m,ex=ex,cells=np.array(ans).tolist(),checks=stats,ct=ct.tolist(),H4=final.tolist())
if __name__=='__main__':
    z=.5
    n,m=map(int,sys.argv[1:3])
    ex=tuple(map(float,sys.argv[3:]))or(1,1,1)
    res=solve(z,n,m,ex)
    (root/f'results/v20virt_fg_{n}_{m}_{"_".join(str(t)for t in ex)}.json').write_text(json.dumps(res,indent=1)+'\n',encoding='utf8')
