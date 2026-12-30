"""Optional second regulator order, compared to a direct 4D matrix calculation."""
from cdrg5 import *
from cdrg5_probe import batch
import pure5_bg as bg
import numpy as np
import resource
def run():
    t=time.time();r,g=regulated(4,2)
    print('cost',time.time()-t,'RSS KiB',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,flush=True)
    print('support',[len(a+b) for a,b in zip(r,g)],flush=True)
    def ev(a,s):
        q=a(*s);return int(q.p)/int(q.q)
    v=np.array([1,1,-1,-1])
    for seed in [11,13,20]:
        p=bg.sample(seed)
        s=[F(int(2*bg.dot(p[i],p[j])*10**17),10**17) for i,j in pairs]
        raw,gh=batch(p,2)
        obs=np.r_[raw,-np.einsum('i,j,ijc->c',v,v,gh)]
        exact=np.array([ev(a,s) for a in (*r,*g)])
        err=max(abs(obs-exact)/(1+abs(exact)))
        print('check',seed,err,flush=True)
        assert err<1.e-11
if __name__=='__main__':run()
