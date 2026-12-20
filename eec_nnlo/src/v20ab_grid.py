"""Deterministic angular density of the five-body primary mixed contribution."""
from v20ab_build import ROOT,bind
from primary_fixed import ring,rest
from primary_sub import four
from scipy.special import roots_legendre
import numpy as np
import json,time,sys

def gauss(n):
    x,w=roots_legendre(n)
    return (1+x)/2,w/2
def tensor(p,K,u,coeff,S):
    a,b=rest(p[:,:2],K,u).transpose(1,0,2)
    outer=lambda x,y:x[:,:,None]*y[:,None,:]
    C=coeff[:,:,None,None]
    T=C[:,0]*np.eye(3)+C[:,1]*outer(a,a)+C[:,2]/2*(outer(a,b)+outer(b,a))+C[:,3]*outer(b,b)
    T[:,1,1]+=S*coeff[:,4]
    return T

def primary(p,u,S,k,E,c,x,wx,batch):
    A=E-u-k*c;B=E-u+k*c
    U=np.broadcast_to(u,S.shape)
    rows=np.stack(np.broadcast_arrays(S[:,None],A[:,None],B[:,None],U[:,None],x),axis=-1).reshape(-1,5)
    values=batch(rows).reshape(len(S),len(x),10)
    sums=np.einsum('kij,i->kj',values,wx)
    K=p[:,2]+p[:,3]
    return tuple(tensor(p,K,u,sums[:,j:j+5],S) for j in (0,5))

def ps(u,n,batch,zs):
    x,w=gauss(n)
    # smooth k=sqrt(E^2-u) at maximum primary mass.
    r,t=[q.ravel() for q in np.meshgrid(x,x,indexing='ij')]
    v=np.stack([1-r*r,t,r,t],axis=1)
    p,j,(S,k,E,c,s)=four(v,u)
    K=p[:,2]+p[:,3]
    ps,ss=primary(p,u,S,k,E,c,x,w,batch)
    weight=np.outer(w,w).ravel()*2*r*j/(8*u)
    return [float((2*weight)@ring(p[:,:1],K,u,ps,z)) for z in zs]
def run(ns,quad=True):
    u=.075
    tab=json.loads((ROOT/'results/primary_fixed.json').read_text(encoding='utf-8'))
    zs=[d['z'] for d in tab['summary']]
    qmc=np.array(tab['raw_PS']['mean'])[:,0]
    se=np.array(tab['raw_PS']['se'])[:,0]
    print('old QMC',qmc,se,flush=True)
    batch=bind(quad)
    out=dict(u=u,z=zs,PS_GS_old=qmc.tolist(),old_se=se.tolist(),runs=[])
    for n in ns:
        start=time.time()
        ans=np.array(ps(u,n,batch,zs))
        pull=(ans-qmc)/se
        print(n,time.time()-start,ans,pull,flush=True)
        out['runs'].append(dict(n=n,PS_GS=ans.tolist(),pull=pull.tolist()))
        (ROOT/'results'/('v20ab_ps_'+('quad' if quad else 'long')+'.json')).write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
if __name__=='__main__':run([int(s) for s in sys.argv[1:] if s.isdigit()],'--long' not in sys.argv)
