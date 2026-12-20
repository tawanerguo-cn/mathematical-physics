"""Smooth axis changes selected on a disjoint training set. No fitted integrals."""
import numpy as np
from v20np5fa_kernels import work,save,load
from v20np5fa_scan import density
from scipy.stats import qmc
from functools import lru_cache
def train(z,n,first,count,tag='edgeraw'):
    path=work/('training_%s_%s_%d_%d_%d.npz'%(tag,z,n,first,count))
    if path.exists():
        with np.load(path)as f:return f['X'],f['V']
    X=[];V=[]
    for seed in range(first,first+count):
        src=load('bulk_%s_%s_%d_%d'%(tag,z,n,seed))
        x=qmc.Sobol(7,scramble=True,seed=seed).random_base2(n)
        f=density(z,x,modes=src['mode'],power=src['power'],beta=src['beta'])
        y=f.sum(2)
        assert np.max(abs(y.sum(0).mean(0)-src['total']))<1e-5
        X.append(x);V.append(y[:,:,2:])
        print('indexed',seed,flush=True)
    np.savez(path,X=X,V=V)
    return np.array(X),np.array(V)
def factor(j,g,c,u):
    if j<4:return c/(c+(1-c)*u)**2
    if g<2:return u**(1/c-1)/c
    a=u**(1/c);b=(1-u)**(1/c)
    return a*b/(c*u*(1-u)*(a+b)**2)
def optimize(X,V,d,steps=4):
    rows=[];k=len(V)
    for h in range(3):
        rv=V[:,h];v=rv@[d*d/2,d,1]
        w=(v**2+.08*rv[:,:,2]**2+.16*(12*rv[:,:,1])**2)
        cases=[(.5,.667,.8,1.,1.25,1.5,2.),(.5,.667,.8,1.,1.25,1.5,2.),
               (.25,.333,.5,.667,.8,1.,1.25,1.5,2.),(.25,.333,.5,.667,.8,1.,1.25,1.5,2.),
               (.5,.667,.8,1.,1.25,1.5)if h else (.8,1.,1.25,1.5)]
        @lru_cache(None)
        def Q(j,c):return factor(j,h,c,X[:,:,j])
        def fit(index):
            pars=[1.]*5
            for i in range(steps):
                for j in range(5):
                    b=w.copy()
                    for l in range(5):
                        if l!=j:b/=Q(l,pars[l])
                    def cost(c):
                        s=(b/Q(j,c))[index].mean(1)
                        return np.mean(s**.75)**(4/3)*(1+.05*np.log(c)**2)
                    pars[j]=min(cases[j],key=cost)
            return pars
        def improvement(index,pars):
            p=np.prod([Q(j,c)for j,c in enumerate(pars)],axis=0)
            b=(v*v)[index]
            return [np.sqrt(np.mean(b/p[index])/np.mean(b)),np.sqrt(np.mean(w[index]/p[index])/np.mean(w[index]))]
        whole=fit(range(k));e=fit(range(0,k,2));o=fit(range(1,k,2))
        rows.append(dict(params=whole,ratio=improvement(range(k),whole),
                         even=e,odd=o,odd_holdout=improvement(range(1,k,2),e),even_holdout=improvement(range(0,k,2),o)))
        print(h,whole,'sec',np.round(rows[-1]['ratio'],2),'hold',np.round([rows[-1]['odd_holdout'],rows[-1]['even_holdout']],2),flush=True)
    return rows
def run(z,n,first,count,d,tag='edgeraw'):
    x,v=train(z,n,first,count,tag)
    w=optimize(x,v,d)
    save('transport_%s_%s_%s'%(tag,z,d),dict(z=z,n=n,first=first,count=count,d=d,tag=tag,groups=w))
    return w
if __name__=='__main__':run(.99,12,81510,6,24)
