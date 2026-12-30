"""Project the same GS/SS stages as v20nags, keeping the last variable y unexpanded."""
from v20rfseven_guard import install,usage
if __name__=='__main__':install(930)
from v20ninefa import work,path
import v20nags_sum as S
import v20nags_eval as F
import v20nags_poly as P
import v20nags_ring as R
from pathlib import Path
from functools import lru_cache
from fractions import Fraction
from types import FunctionType
import numpy as np
from math import prod
import time,json


def stage(gs,z):
    existing=R.path(gs,z).with_suffix('.st.gz')
    if existing.exists():return existing
    fn=work/existing.name
    if not fn.exists():
        Y={}
        if P.basefile.exists():
            angular=P.basis()
        else:
            from v20nags_proj import transform,spin
            raw=transform()
            angular={k:spin(raw,k) for k in sorted({v[-1]for v in raw})}
        for name,v in P.stabilize(angular).items():
            for i,p in enumerate((P.gpoly if gs else P.spoly)(v,z)):
                Y[name,i]=p
        P.save(fn,Y)
    return fn


def dense(n,scale):
    # Transform over Z first. The denominator is divided only at the end.
    f,g=P.integer(n)
    v,deg=P.odds(f,True,Fraction(1,2))
    a=np.zeros(tuple(1+x for x in deg))
    for power,q in v.terms():a[power]=float(q)
    return a/(float(scale)*g)


@lru_cache(5)
def table(gs,br,z):
    cache=work/f'base_{int(100*z):02d}_{int(gs)}{br}.npz'
    if cache.exists():
        with np.load(cache,allow_pickle=False)as h:
            data=json.loads(str(h['metadata']))
            return {k:(h[k],d)for k,d in data.items()}
    fn=stage(gs,z)
    raw=P.load(fn)
    T={}
    for key in sorted({k for k,i in raw}):
        f=raw[key,br]
        if not f.n:continue
        scale,factors=f.d.factor()
        den=[([[*map(int,m),float(v)]for m,v in p.terms()],int(h))for p,h in factors]
        T[key]=(dense(f.n,scale),den)
        if br==2:
            g=raw[key,3]
            if not g.n:continue
            n=g.n*(f.d//g.d)
            assert n*g.d==g.n*f.d
            T[key+'+']=(dense(n,scale),den)
    np.savez_compressed(cache,metadata=json.dumps({k:d for k,(_,d)in T.items()}),**{k:v for k,(v,_)in T.items()})
    return T


def evaluate(poly,T,p,q,y):
    i,j,k,l=poly.shape
    x=F.powers(T,i)@poly.reshape(i,-1)
    x=x.reshape(len(T),j*k,l).transpose(1,0,2).reshape(j*k,-1)
    a,b=np.broadcast_arrays(p,q)
    M=(F.powers(a.ravel(),j)[:,:,None]*F.powers(b.ravel(),k)[:,None,:]).reshape(a.size,-1)
    z=(M@x).reshape(a.shape+(len(T),l))
    # Evaluate the same Bernstein numerator by homogeneous Horner in y.
    v=z[...,-1,None]
    r=1-y
    w=r
    for d in reversed(range(l-1)):
        v=v*y+w*z[...,d,None]
        w=w*r
    return v


def coeff(gs,br,T,p,q,h,G,W,z):
    t=T[None,None,:,None]
    g,w=G[...,None,None],W[...,None,None]
    y=h[None,None,None,:]*(1-t)*(1-t*g)/(1-t*w)
    a,b=(p,q)if gs else (G,W)
    tags=(t,a[...,None,None],b[...,None,None],y)
    out={};D={}
    for key,(poly,den)in table(gs,br,z).items():
        f=evaluate(poly,T,a,b,y)
        for u,n in den:
            k=str(u)
            if k not in D:D[k]=sum(c*prod(x**i for x,i in zip(tags,r)if i)for *r,c in u)
            f=f/(D[k]**n)
        if key.endswith('+'):
            out[key[:-1]]+=f*((1-p)/(1-float(z)*p)-p)[...,None,None]
        else:out[key]=f
    return out


def bind():
    fn=FunctionType(F.density.__code__,dict(F.density.__globals__,coeff=coeff),'density',F.density.__defaults__)
    env=dict(S.evaluate.__globals__,density=fn)
    alt=FunctionType(S.evaluate.__code__,env,'evaluate',S.evaluate.__defaults__)
    env['evaluate']=alt
    return alt


def spectrum(z,n,ref=False,verbose=True):
    z=Fraction(str(z))
    eval0=S.evaluate if ref else bind()
    start=time.monotonic()
    ans={}
    for gs,key in [(True,'GS'),(False,'SS')]:
        Q=[]
        for i in range(3):
            v=eval0(gs,i,n,powers=(2,2,2,2),z=z)[1:]
            if verbose:print(z,n,key,i,v,round(time.monotonic()-start,2),usage(),flush=True)
            Q.append(v)
        ans[key]=sum(Q)
    return ans


if __name__=='__main__':
    import sys
    for s in sys.argv[1:]:
        z,n=s.split(':')
        a=spectrum(float(z),int(n))
        if float(z)in (.25,.5,.75):
            b=spectrum(float(z),int(n),True)
            print('difference',{k:(a[k]-b[k]).tolist()for k in a},flush=True)
        table.cache_clear()
