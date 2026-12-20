"""Independent SS projection by transforming whole events before antenna subtraction."""
from angle_flow import push, norm, sij, ROOT, net, stats
from primary_local import kin
from primary_sub import antenna, born, p2, recoil
from multiprocessing import Pool
import numpy as np,json,sys,time

def massless(p):
    return np.concatenate([norm(p)[:,:,None],p],axis=2)

def events(v,z):
    # seed virtuality chosen before the stretch. r is uniform, logit(r) is the shift
    r=v[:,7]
    a=v[:,5]
    odds=z/(1-z)*(1-r)/r
    f=a*(1-a)*odds
    lam=4*f/(1+np.sqrt(1+4*f))**2
    dl=lam*(1-lam)/(1+lam)/(r*(1-r))
    e=v[:,0]
    j4=e**3*(1-lam)**2*dl
    p,t,K,S,u,x,y=kin(v,lam)
    # total powers at phase-space level. x<y before deformation only.
    q,w=push(p[:,:,1:],2,3,z,2)
    B=j4*w*born(massless(q))*3/32
    def calc(t):
        t,w=push(t[:,:,1:],2,3,z,2)
        U=sij(t,2,3)
        X=sij(t,0,4);Y=sij(t,1,4)
        SS=sij(t,0,1)+X+Y
        # swap Q and Qbar for the recoil map so it always fixes the farther spectator
        T=massless(t)
        T[X>Y,:2]=T[X>Y,1::-1]
        xx=np.minimum(X,Y)/SS;yy=np.maximum(X,Y)/SS
        P=p2(T,SS,xx,yy,U)
        sub=2*antenna(xx,yy)/SS*born(recoil(T))
        return (j4*S*v[:,2]/32)*w*(P-sub)
    u=v.copy();u[:,4]=(v[:,4]+.5)%1
    return np.column_stack([.5*(calc(t)+calc(kin(u,lam)[1])),B])

def work(arg):
    z,n,seed=arg
    return net(lambda v:events(v,z),8,n,seed)
def run(n=15,reps=12):
    old=json.loads((ROOT/'results/primary_ss.json').read_text())['entries']
    rows=[];start=time.time()
    with Pool(6) as pool:
        for k,ref in enumerate(old):
            z=ref['z']
            out=stats(pool.map(work,[(z,n,910013+255*k+i) for i in range(reps)]))
            m,s=np.array(out['mean']),np.array(out['se'])
            target=[ref['mean'][0],ref['integrated_born']]
            pull=(m-target)/np.hypot(s,[ref['se'][0],0])
            print(z,m,s,target,pull,time.time()-start,flush=True)
            out.update(z=z,target=target,pull=pull.tolist(),rr_ref_se=ref['se'][0])
            rows.append(out)
            data=dict(rows=rows,columns=['RR-A SS','3Bss/2'],seed='910013+255*k+i',power=n,reps=reps)
            (ROOT/'results/angle_flow_ss.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':run(*map(int,sys.argv[1:]))
