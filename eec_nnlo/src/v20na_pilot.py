from v20na_pssum import *
from v20nasoft import grid as _grid
def grid(n,p):
    x,w=_grid(n,1)
    if p==-1:return np.sin(.5*np.pi*x)**2,w*np.sin(np.pi*x)*(.5*np.pi)
    if p==-2:return x*x*(3-2*x),6*w*x*(1-x)
    if p==-3:return x*x,2*x*w
    if p==-4:return x*x*(1.5-.5*x),w*x*(3-1.5*x)
    return _grid(n,p)
def points(z,nq,nt,p=1):
    a,d=p if isinstance(p,tuple)else (p,p)
    q0,dq=grid(nq,a)
    q0=np.r_[q0*(1-z),1-z+q0*z]
    dq=np.r_[dq*(1-z),dq*z]
    t,dt=grid(nt,d)
    return np.repeat(q0,len(t)),np.tile(t,len(q0)),(dq[:,None]*dt).ravel()
def pilot(z,nq,nt,nl,ng,qdeg=1.12,lp=1.45,ap=1.5,nh=2,outer=14,low='.00027',high='.007',quad_count=1):
    q,t,w=points(z,nq,nt,qdeg)
    rule=angular(ng,ap)
    hdata=hgrid(nh,low,high,outer)
    st=perf_counter();rows=[]
    for sec in np.array_split(np.arange(len(q)),max(1,len(q)//48)):
        k=q[sec,None];x=t[sec,None];E=1-z
        xmax=np.minimum(E/k,z/(1-k));u,W,b=hdata
        h=xmax*u
        L=np.log(k*(1-k)/(E*z)*(xmax*x*b)**2)
        A=soft(z,k,h,x);Q=sampled(z,k,h,x,rule)
        l,dl=grid(nl,lp);S=(1-x)*(1-x*k*(1-k)*h*h/(E*z))
        vals=rings(z,k[...,None],h[:,:,None],x[...,None],l,rule=rule)
        cond=(~np.isfinite(vals))|(abs(vals)>500)
        cond[:,:quad_count]=True
        if np.any(cond):
            i,j,m=np.where(cond)
            vals[i,j,m]=rings(z,k[i,0],h[i,j],x[i,0],l[m],quad=True,rule=rule)
        core=np.sum((vals-Q[:,:,None])*(dl/l),axis=-1)
        R=core+A*np.log(S)
        rows.append([shifted(v,W,L[:,0])for v in (A,R,core)]+[np.max(abs(vals)),int(np.sum(cond))])

    a,b,c=[np.vstack([v[i]for v in rows])for i in range(3)]
    return dict(z=z,order=[nq,nt,nl,ng,nh,outer],settings=[qdeg,lp,ap,low,high,quad_count],
                seconds=perf_counter()-st,peak=max(r[3]for r in rows),retried=sum(r[4]for r in rows),
                pole=(w@a).astype(float).tolist(),finite=(w@b).astype(float).tolist(),core=(w@c).astype(float).tolist())
if __name__=='__main__':
 for s in sys.argv[1:]:
    n=int(s)
    v=pilot(.5,n,n,n,n+2)
    print(v,flush=True)
    (ROOT/f'results/v20na_pilot_{n}.json').write_text(json.dumps(v,indent=1)+'\n',encoding='utf8')
