import numpy as np
from primary_ss import phase,integrand
from primary_ss_reduce import real,virtual
from abrr_tree import dot
def run():
    rng=np.random.default_rng(93552)
    v=rng.uniform(.15,.85,size=(5,5))
    for z in [.01,.5,.99]:
        direct=[]
        for w in v:
            l=128
            h,b=np.meshgrid((np.arange(l)+.3)/l,np.arange(4)/4)
            pts=np.tile([*w[:3],0,*w[3:],0],(4*l,1))
            pts[:,3]=b.ravel();pts[:,6]=h.ravel()
            direct.append(integrand(pts,z)[:,0].mean())
        M=real(v,z)
        q=real(v,z,14)
        err=lambda x,y: np.max(abs(x-y)/np.maximum(1,np.abs(y)))
        w=virtual(v[:,:3],z)
        vv=np.column_stack([np.repeat(v[:,:3],9,axis=0),np.tile((np.arange(9)+.37)/9,len(v))])
        hard=integrand(vv,z,False).reshape(len(v),9).mean(axis=1)
        a=phase(vv,z)[0];x,y=a[:,2],a[:,3]
        ang=dot(x,y)/(2*x[:,0]*y[:,0])
        print(z,err(M,direct),err(M,q),err(w,hard),max(abs(ang-z)))
        assert max(err(M,direct),err(M,q),err(w,hard))<1.e-9
        assert max(abs(ang-z))<3e-14
if __name__=='__main__':run()
