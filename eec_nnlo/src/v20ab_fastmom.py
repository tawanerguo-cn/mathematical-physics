"""Tensor contractions of Mellin jets with at most one explicit endpoint log."""
from v20ab_rrmoment import modes,ctx,arb,arb_series,prod
from v20ab_rrfan import det
import numpy as np
from functools import lru_cache
from math import factorial

@lru_cache(None)
def matrix(n,g,depth):
    with ctx.workdps(82+n):
        old=ctx.cap
        try:
            ctx.cap=depth+1
            nu=arb_series([0,1])
            a=modes(n,g,int(g>0),nu)
            return np.asarray([[[float(col[k]) for col in r] for r in a] for k in range(depth+1)])
        finally:ctx.cap=old

@lru_cache(None)
def nodes(n):
    return np.sin(np.pi*(np.arange(n)+.5)/(2*n))**2

def pack(bits,entry,n,scales=None,degree=None,prefix=1,inds=None):
    M=np.array(entry['M'],dtype=int)
    d=len(M)
    if inds is None:inds=np.array([x.ravel() for x in np.meshgrid(*([np.arange(n)]*d),indexing='ij')])
    x=nodes(n)[inds]
    b=np.asarray(scales if scales is not None else np.ones(d))[:,None]
    p=np.asarray(degree if degree is not None else np.ones(d,int))[:,None]
    den=b+(1-b)*x
    eta=(x/den)**p
    mul=np.prod(p*b/den*eta/x,axis=0)
    raw=np.ones_like(eta)
    for j,v in enumerate(M):
        for i,h in enumerate(v):
            if h>0:raw[i]*=eta[j]**h
    raw[prefix:]*=.5
    J=mul*det(tuple(map(tuple,entry['M'])))*np.prod(raw,axis=0)/np.prod(eta,axis=0)
    a=np.asarray(bits)[:,None]
    U=np.where(a,1-raw,raw)
    V=np.where(a,raw,1-raw)
    return U,V,x,inds,J,p[:,0]

def jetsmul(a,b):
    return np.array([sum(a[i]*b[k-i] for i in range(k+1)) for k in range(len(a))])
def contract(x,inds,jac,degree,gamma,u,base,derivs,n):
    d=len(gamma)
    gamma=np.array(gamma)*degree
    depth=1+sum(int(k>0) for k in gamma)
    phi=np.log(u)-gamma@np.log(x)
    pref=jac*np.prod(x[gamma>0],axis=0)
    exp=np.array([phi**i/factorial(i) for i in range(depth+1)])
    res=np.zeros_like(exp)
    W=[matrix(n,int(g),depth)[:,ind,:] for g,ind in zip(gamma,inds)]
    # Given a pointwise value at the nodes, shift each formal logarithm by
    # its one-dimensional Mellin moment and subtract its evaluated log.
    obj=base.copy()
    for i,v in enumerate(derivs):obj-=v*degree[i]*np.log(x[i])
    b=exp
    for w in W:b=jetsmul(b,w[:,:,0])
    res[1:]+=b[:-1]*obj
    for i,g in enumerate(gamma):
        if np.all(derivs[i]==0):continue
        b=exp
        for j,w in enumerate(W):b=jetsmul(b,w[:,:,int(i==j)])
        m=int(g==0)
        res[m:]+=b[:depth+1-m]*(derivs[i]*degree[i])
    out=np.zeros(d+2)
    out[-depth-1:]=np.sum(res*pref,axis=-1,dtype=np.longdouble)
    return out
