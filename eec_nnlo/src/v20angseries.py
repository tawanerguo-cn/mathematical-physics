"""A convergent finite-coefficient series, using explicitly specified radical inverses.
No dimensional differencing or invariant cut is used. Halton nodes are generated exactly
up to conversion to binary floating point. See derivations/v20angbulk.md for convergence.
"""
import argparse,math
from pathlib import Path
import numpy as np
from v20angbulk import sample,root,kernel
primes=(2,3,5,7,11,13,17,19,23)
def halton(i,j):
    ids=np.arange(i,j,dtype=np.int64)
    ans=np.empty((len(ids),9))
    for k,p in enumerate(primes):
        y=ids.copy();a=np.zeros(len(ids));base=1.
        while y.any():
            y,q=np.divmod(y,p)
            base/=p
            a+=base*q
        ans[:,k]=a
    return ans
def window(x,n):
    # Split the energy-ordering coordinate into its six branches.
    delta=2.**(-3-math.sqrt(n+1))
    u=x.copy();u[:,0]=(6*u[:,0])%1
    return np.prod(np.clip(np.minimum(u,1-u)/delta-1,0,1),axis=1)
def block(z,n,scale=12.,extended=False,part=0,parts=1):
    """Nth partial sum S_n, including the two poles for diagnostic use.
    For distributed evaluation sum the partial arrays for 0<=part<parts once.
    """
    if z!='C' and not 0<float(z)<1:raise ValueError('0<z<1')
    if not 0<=part<parts or not 0<=n<=48:raise ValueError('invalid shard or unsupported node precision')
    N=2**n;start=1+N*part//parts;end=1+N*(part+1)//parts
    res=np.zeros((6,3),dtype=np.longdouble)
    for i in range(start,end,128):
        x=halton(i,min(i+128,end))
        g=window(x,n);valid=g>0
        if not np.any(valid):continue
        for k in range(3):
            v,_=sample(x[valid],k,z,scale,extended)
            res+=(v*g[valid,None,None]).sum(0,dtype=np.longdouble)
    return (res/N).astype(float)
def remainder(z,n,raw=None,order=18,**kw):
    """Physical real five-body remainder: S_n minus integrated angular projection.
    Only the infinite sum has the intended meaning. The finite cutoff itself is diagnostic.
    """
    from v20angpoints import evaluate
    val=block(z,n,**kw)
    val[:5]-=evaluate(z,raw,order)[0]
    return val
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('z');p.add_argument('n',type=int)
    p.add_argument('--scale',type=float,default=12)
    p.add_argument('--extended',action='store_true')
    p.add_argument('--part',type=int,default=0);p.add_argument('--parts',type=int,default=1)
    a=p.parse_args()
    print('S_n for R* (-2,-1,0), truncated unvalidated')
    print(block(a.z,a.n,a.scale,a.extended,a.part,a.parts))
