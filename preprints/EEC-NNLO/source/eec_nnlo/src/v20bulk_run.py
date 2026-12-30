"""Bounded, randomized integration probes of the untransported 4D remainder."""
from v20bulk import *
from scipy.stats import qmc
from time import perf_counter
import json

def radial(q,scale):
    # Density proportional to min(sqrt(t/scale),1) in dlog(t).
    l=2+np.log(2/scale)
    w=l*q
    return np.where(w<2,scale*(w/2)**2,scale*np.exp(w-2)),np.where(w<2,2/q,l)

def nodes(raw,j,mode=1,power=(1.65,1.85,1.3,1.2)):
    k=(raw[:,0]*6).astype(int)
    r=np.column_stack([6*raw[:,0]-k,raw[:,1:4]])
    x,y,a,b=(r**np.array(power)[None,:]).T
    idx=np.arange(len(k))
    i=k%3;h=(i+1+k//3)%3
    e=np.empty((3,len(x)))
    e[i,idx]=1;e[h,idx]=x;e[3-i-h,idx]=x*y
    th=raw[:,6]*2*np.pi;ph=raw[:,7]*2*np.pi
    jac=6*np.prod(np.array(power)/r,axis=1)
    if mode&4:
        # Balance a common double-soft scale against independent samples of
        # r,s at the size of the third anchor. The Jacobian is the inverse
        # of the *whole* mixture density with respect to dlog(r) dlog(s).
        ar,br=power[2:]
        jac=6*power[0]*power[1]/(r[:,0]*r[:,1])
        q,g=r[:,2],r[:,3]
        mix=q<.5
        q=2*q-np.where(mix,0,1)
        lo=g<.5;G=2*g-np.where(lo,0,1)
        aa=q**ar;bb=G**br
        def kappa(i):return np.maximum(.02,np.minimum(.55,.8*x*y/e[i]))
        K,L=kappa(0),kappa(int(j==0))
        def soft(z,k):
            l=(1-np.log(k))*z
            return np.where(l<1,k*l,k*np.exp(l-1))
        a=np.where(mix,np.where(lo,aa,aa*bb),soft(q,K))
        b=np.where(mix,np.where(lo,aa*bb,aa),soft(g,L))
        M=np.maximum(a,b);m=np.minimum(a,b)
        h1=M**(1/ar)*(m/M)**(1/br)/(2*ar*br)
        h2=np.minimum(a/K,1)*np.minimum(b/L,1)/((1-np.log(K))*(1-np.log(L)))
        jac*=2/(h1+h2)
    elif mode&1:
        # A common soft scale and a ratio. Recover one subcube from each
        # half of an already uniform coordinate before the power map.
        small=r[:,3]<.5
        c=2*r[:,3]-np.where(small,0,1)
        jac*=2*r[:,3]/c
        b=c**power[3]
        a,b=np.where(small,a,a*b),np.where(small,a*b,a)
    tau=lambda i: .3*np.minimum(1,x*y/e[i])**2
    t,dt=radial(raw[:,4],tau(0))
    u,du=radial(raw[:,5],tau(1) if not j else (.38 if j==1 else .055))
    if mode&2:
        # Fixed comparison domains also cover all supports and their faces.
        a,b=4*a*e[0],(16 if j==2 else 4)*b*e[int(j==0)]
    return np.column_stack([e.T,a,b,t,u,th,ph]),jac*dt*du

def run(n,seed,mode=1,rot=2,verify=0,save=False):
    t0=perf_counter();rows=[]
    for j in range(3):
        raw=qmc.Sobol(8,bits=48,seed=seed+787*j).random_base2(n)
        xyz,w=nodes(raw,j,mode)
        f=sample(j,xyz,rot,not mode&2)
        val=f[:,4]*w[:,None]
        obs=val@weights
        worst=np.argsort(-abs(obs))
        check=worst[:verify];disp=0
        if verify:
            ref=sample(j,xyz[check],rot,not mode&2,True)[:,4]*w[check,None]
            disp=float(np.max(abs((val[check]-ref)@weights))/len(obs))
        peak=worst[0]
        print(n,seed,mode,j,'mean/norm/peak/ref',np.round([obs.mean(),np.linalg.norm(obs)/len(obs),obs[peak]/len(obs),disp],4),
              'arg',xyz[peak].round(5),'parts',(f[peak]@weights).round(6),flush=True)
        if save:np.savez_compressed(folder/f'trial_{seed}_{mode}_{j}.npz',xyz=xyz,w=w,f=f)
        rows.append(dict(chart=j,colors=val.mean(0).tolist(),mean=float(obs.mean()),
            rms=float(np.linalg.norm(obs)/len(obs)),peak=float(obs[peak]/len(obs)),peak_row=xyz[peak].tolist(),
            peak_decomposition=(f[peak]@weights).tolist(),ref_max=disp))
    print('sum/time',sum(x['mean'] for x in rows),perf_counter()-t0,flush=True)
    return dict(n=n,seed=seed,mode=mode,rot=rot,checks=verify,charts=rows,
        total=sum(x['mean'] for x in rows),seconds=perf_counter()-t0)
