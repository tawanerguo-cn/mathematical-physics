"""Joint soft-detector, spectator and transverse scales for nonflavour Qpair."""
from v20np5 import np,ct,kernel,reference,read,qmc,root
import json
DEFAULT=(1.55,1.65,2.,1.4,1.2,1.15)
ALT=(1.35,1.85,2.4,1.55,1.25,.9)
def conditional(v,s,p):
    # x**(1/p) has density proportional to 1/(x**(1/p)+s).
    u=s**(1/p)
    L=np.log1p(1/u)
    return (u*np.expm1(v*L))**p,p*L/(-np.expm1(-v*L))
def points(z,nodes,orientation=1,wide=False,pars=DEFAULT):
    u=np.asarray(nodes,float)
    if not 0<z<1 or u.ndim!=2 or u.shape[1]!=5 or not np.all((u>0)&(u<1)):raise ValueError('open cube')
    px,pr,pa,pq,pv,b=pars
    def warp(v,p):
        A=v**p;B=(1-v)**p
        return A/(A+B),B/(A+B),p*A*B/((A+B)**2*v*(1-v))
    X,R,A,Q,Y=u.T
    a,ab,da=warp(A,pa);v,_,dv=warp(Y,pv)
    s=(a*ab)**b
    r,Lr=conditional(R,s*s,pr)
    q,Lq=conditional(Q,s,pq)
    x=.5*X**px
    args=np.ascontiguousarray(np.c_[x,r,a,ab,q,v])
    out=np.empty((len(args),3,3,4))
    kernel(int(wide)).np5_unit(ct.c_int(len(args)),ct.c_double(z),ct.c_void_p(args.ctypes.data),
                               ct.c_int(orientation),ct.c_void_p(out.ctypes.data))
    # Redistribute the terms constant in q with unit density.
    B=np.log(2.)
    A0=out[:,:,:,2];A1=out[:,:,:,3]
    c0=B*A0;c1=B*A1+.5*B*B*A0*np.array([2.,1.,2.])[None,:,None]
    out[:,:,:,0]=c0+(out[:,:,:,0]-c0)*(q*Lq)[:,None,None]
    out[:,:,:,1]=c1+(out[:,:,:,1]-c1)*(q*Lq)[:,None,None]
    if not np.isfinite(out).all():raise ArithmeticError('non-finite Qpair')
    return out.sum(1)*(px*X**(px-1)*Lr*da*dv)[:,None,None]

def report(z,bits,n,seed,tag):
    refs,shift=reference(z)
    control=np.array([16,21,14.5])
    rows=[]
    pars=DEFAULT if tag=='main' else ALT
    for k in range(n):
        m=seed+1049*k
        x=qmc.Sobol(5,bits=48,scramble=True,seed=m).random_base2(bits)
        y=points(z,x,k%2,pars=pars)
        c=y[:,:,1]+control*(y[:,:,0]-refs[:,0])
        indices=np.unique(np.r_[np.argsort(abs(c),axis=0)[-4:].ravel(),
                                 np.argsort(np.minimum(x,1-x),axis=0)[:3].ravel()])
        w=points(z,x[indices],k%2,wide=True,pars=pars)
        err=(w-y[indices])
        delta=np.sum(abs(err[:,:,1]+control*err[:,:,0]),axis=0)/len(y)
        rows.append(dict(seed=m,mean=y.mean(0).tolist(),prefix=y[:len(y)//2].mean(0).tolist(),
                         peak=(abs(c).max(0)/len(y)).tolist(),checked=len(w),error=delta.tolist()))
        print(z,tag,k,np.round(c.mean(0),2),np.round(abs(c).max(0)/len(y),2),flush=True)
    def stat(q):return dict(mean=q.mean(0).tolist(),se=(q.std(0,ddof=1)/np.sqrt(n)).tolist())
    def summary(key):
        y=np.array([r[key] for r in rows])
        c=y[:,:,1]+control*(y[:,:,0]-refs[:,0])
        return dict(rows=stat(y),controlled=stat(c),H5_minus_B=stat(c+shift))
    d=dict(z=z,reference=refs.tolist(),shift=shift.tolist(),powers=pars,control=control.tolist(),
           bits=bits,replicas=rows,full=summary('mean'),prefix=summary('prefix'))
    (root/f'results/v20np5b_qpair_{z}_{tag}.json').write_text(json.dumps(d,indent=1)+'\n',encoding='utf8')
    print('Qpair',d['full']['controlled'],flush=True)
    return d
if __name__=='__main__':
    import argparse
    a=argparse.ArgumentParser()
    a.add_argument('z',type=float,choices=[.25,.5,.75])
    a.add_argument('tag',choices=['main','other'])
    opt=a.parse_args()
    report(opt.z,13,8,1351993+int(1.e5*opt.z)+(opt.tag=='other')*241001,opt.tag)
