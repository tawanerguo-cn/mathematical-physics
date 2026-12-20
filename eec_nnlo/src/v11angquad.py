from v11ang import *
import numpy as np
from scipy.special import roots_legendre
from functools import cache
from math import pi,sqrt
@cache
def read():
    return [json.load(gzip.open(root/f'build/v11ang/{k}.gz','rt')) for k in cols]
@cache
def tensor():
    mat=np.zeros((27,27,6,20,20))
    for i,(E,q) in enumerate(read()):
        for (u,v,g,j),w in q:
            mat[u,g,i,v,j]=float(Q(w))
    return mat.reshape(27,-1)
def points(t,n,phase=.35):
    alpha=(np.arange(n)+phase)*pi/n;beta=(np.arange(n)+phase)*pi/n
    y=np.cos(alpha)[:,None];d=np.cos(beta)[None,:]
    u=1-2*t;w=2*sqrt(t*(1-t))
    p=1-2*float(T);s=sqrt(1-p*p)
    v=sqrt(3)*w*d;g=p*u+s*w*y
    j=sqrt(3)*((p*w-s*u*y)*d+s*np.sin(alpha)[:,None]*np.sin(beta)[None,:])
    return u,v,g,j
def eval0(t,n,phase=.5,degree=2):
    u,v,g,j=points(t,n,phase)
    m,p=27,20
    # integrate both signs of alpha for the relative azimuth
    def powers(q,k):
        return np.cumprod(np.concatenate((np.ones(q.shape+(1,)),np.broadcast_to(q[...,None],q.shape+(k-1,))),axis=-1),axis=-1)
    N=(powers(g[:,0],m)@(powers(np.asarray(u),m)@tensor()).reshape(m,-1)).reshape(n,6,p,p)
    mid=powers(v,p)
    # v and j simultaneous sign symmetric, but beta ranges 0..pi and both signs of sin(beta) needed
    flip=sqrt(3)*2*sqrt(float(T)*(1-float(T)))*np.sin((np.arange(n)+phase)*pi/n)[:,None]*np.sin((np.arange(n)+phase)*pi/n)[None,:]
    out=np.zeros(6)
    for y in (j,j-2*flip):
        num=np.einsum('abk,abik->abi',powers(y,p),np.einsum('acik,bi->abck',N,mid[0], optimize=True),optimize=True)
        vals=[float(c),*(float(a)*x for x in [(1-u)/3,(2+u-v)/6,(2+u+v)/6,(1-g)/3,(2+g-y)/6,(2+g+y)/6]),*[float(S)/3]*3]
        M={m:sum(x for x,(i,k) in zip(vals,edges) if m>>i&1 and m>>k&1)for m in dep}
        d=np.broadcast_arrays(*vals[1:7]);z=prod(d)
        # W = (prod_{k!=0}d_k)^2/sum_i(prod_{k!=i}d_k)^2.
        ww=sum(prod(d[:i]+d[i+1:])**degree for i in range(6))
        w=prod(d[1:])**degree/ww
        for i,(E,q) in enumerate(read()):
            den=prod(M[m]for m in E)
            out[i]+=np.mean(num[:,:,i]*w/den)
    return out*(3*t)
def run(n,degree=2):
    ref=json.loads((root/'results/v11angface.json').read_text())
    p,f=np.array([ref[k]for k in cols]).T
    x,w=roots_legendre(n)
    d=np.array([eval0(t,2*n,degree=degree)for t in (1+x)/2])
    val=f+(w/(x+1))@(d-p)
    log(n,degree,val,d[0],p)
    return val.tolist()
if __name__=='__main__':
    np.set_printoptions(precision=12)
    for n in [12,24,48,72]:run(n)
