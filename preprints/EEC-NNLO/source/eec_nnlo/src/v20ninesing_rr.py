"""Recheck the local RR independent variables at small and large z.
The hyperbolic radial chart clusters sqrt(P) near the recoil transition.
"""
from v20ninesing import ROOT,DATA,guard,path,record,read,SIDES
if __name__=='__main__':guard()
import sys,time,math
import v20srr as rr
import numpy as np
from scipy.special import hyp2f1

def change(z,u,variant):
    a=u[:,0].copy()
    if variant=='standard':return u,np.ones(len(u))
    v=u.copy()
    k=math.sqrt(z/(1-z))
    if variant=='asinh':
        beta=math.asinh(k)
        v[:,0]=np.sinh(beta*a)/k
        jac=beta*np.cosh(beta*a)/k
    elif variant=='atan':
        beta=math.atan(k)
        v[:,0]=np.tan(beta*a)/k
        jac=beta*(1+(v[:,0]*k)**2)/k
    else:raise ValueError(variant)
    return v,jac

def calc(z,m,n,rep,seed,variant):
    z=float(z);start=time.perf_counter();rows=[];peak=0.;rescued=0;tail=[];rms=[];delta=[]
    for j in range(rep):
        u,jac=change(z,rr.net(m,seed+j),variant)
        q=rr.batch(z,u,n)
        rescued+=int(np.sum(q[:,4]))
        v=q[:,:4]*jac[:,None]
        H=v[:,:3].sum(1)
        peak=max(peak,float(np.max(np.abs(H))))
        tail.append(float(np.sum(np.sort(np.abs(H))[-8:])/len(v)))
        rms.append(float(np.sqrt(np.mean(H*H))))
        rows.append([a.mean(0).tolist()for a in (v[:len(v)//2],v)])
        j0=min(2048,len(v))
        r=rr.batch(z,u[:j0],n+16)
        dv=(r[:,:3]-q[:j0,:3])*jac[:j0,None]
        delta.append([float(dv.sum(1).mean()),float(np.abs(dv).sum(1).mean())])
    a=np.array(rows);T=np.column_stack((a[:,1,:3],a[:,1,:3].sum(axis=1)))
    out=dict(z=str(z),m=m,radial=n,rep=rep,seed=seed,variant=variant,mean=rr.component(a[:,1].mean(0)),
            half=rr.component(a[:,0].mean(0)),se=dict(zip((*rr.CHANNELS,'total'),map(float,T.std(0,ddof=1)/rep**.5))),
            phase=float(a[:,1,3].mean()),phase_exact=float(hyp2f1(3,3,8,z)/322560),
            peak=peak,rescued=rescued,seconds=time.perf_counter()-start,per_seed=a[:,1].tolist(),
            rms=rms,largest_eight_abs_contributions=tail,radial_pairs=delta,
            radial_abs_mean=float(np.mean(delta,axis=0)[1]),radial_signed_mean=float(np.mean(delta,axis=0)[0]))
    print(z,m,n,rep,variant,out['mean']['total'],out['se']['total'],np.mean(rms),out['radial_abs_mean'],out['seconds'],flush=True)
    return out

def run(z,j):
    p=path(z,'warp',j)
    if p.exists():return read(p)
    if j==0:
        D={s:calc(z,12,32,3,1325977,s) for s in ('standard','asinh','atan')}
    else:
        m,n,r,seed,s={1:(16,40,8,7194433,'asinh'),2:(17,44,8,3029981,'atan'),
                      3:(16,40,8,9517313,'standard'),4:(17,44,8,1018077,'asinh')}[j]
        D=calc(z,m,n,r,seed,s)
    record(p,D)
    return D
if __name__=='__main__':
    for z in sys.argv[2:]:
        for j in map(int,sys.argv[1]):run(z,j)
