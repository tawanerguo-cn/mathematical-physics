"""Deterministic positive-u closure of the double-secondary angular projection."""
import numpy as np
from v20ab_grid import ROOT,gauss,primary,bind
from primary_ss import phase
from nlo_ss import components
from abrr_virt import remainder
import time,json,sys

def sspoints(n,z):
    r,w=gauss(n)
    t,h,a=[u.ravel() for u in np.meshgrid(r,r,r,indexing='ij')]
    weight=np.einsum('i,j,k->ijk',w,w,w).ravel()
    b=np.stack([t,h,a,0*t],axis=1)
    for sl in np.array_split(np.arange(len(weight)),(len(weight)+383)//384):
        p,j,kin=phase(b[sl],z)
        yield p,j*weight[sl],kin
def ss(z,n,batch,rv=True):
    t,w=gauss(n)
    t,w=t*t*(3-2*t),w*6*t*(1-t)
    total=np.zeros(2)
    for p,j,(S,k,E,c,s,u) in sspoints(n,z):
        _,T=primary(p,u,S,k,E,c,t,w,batch)
        # μ = h/r, 1-μ² = (1-z) u/(z k²)
        l=(1-z)*u/(z*k*k)
        ss=l*(T[:,0,0]+T[:,1,1])/2+(1-l)*T[:,2,2]
        total[0]+=j@(ss/(8*u))
        if rv:
            K=p[:,2]+p[:,3]
            H=0
            for a in [np.pi/4,3*np.pi/4]:
                q=p.copy()
                q[:,2,1]=p[:,2,1]*np.cos(a)
                q[:,2,2]=p[:,2,1]*np.sin(a)
                q[:,3]=K-q[:,2]
                H+=remainder(q)/2
            total[1]+=j@(H/16)
    return [*total,float(sum(total)+1.5*float(components(z)[0]))]
def run(z,ns):
    batch=bind(False)
    ref=next(x for x in json.loads((ROOT/'results/primary_ss_reduce.json').read_text(encoding='utf-8'))['raw'] if x['z']==z)
    out=dict(z=z,old=ref['mean'],old_se=ref['se'],grid=[])
    for n in ns:
        start=time.time()
        x=ss(z,n,batch)
        print(n,x,time.time()-start,flush=True)
        out['grid'].append(dict(n=n,values=x))
        (ROOT/'results'/('v20ab_ss_'+str(z)+'.json')).write_text(json.dumps(out,indent=2,allow_nan=False)+'\n',encoding='utf-8')
if __name__=='__main__':run(float(sys.argv[1]),list(map(int,sys.argv[2:])))
