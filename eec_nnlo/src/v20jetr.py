"""Compatibility of quadratic angular periods with logarithmic integration."""
from v20jet4 import *
from functools import lru_cache
def ring():
    return Ctx.get(('x','y','r','s','u','v','t','a','d','c','e','w'))
def make(I,blocks=(),allvars=False):
    ring0=ring();g=ring0.gens()
    x,y,r,s=g[:4]
    Z=(x,y,r,s)
    masks=tuple(sorted(set(I)-{15}));assert len(masks)<=2
    if 15 not in I:masks=masks[1:]
    base=min(I) if 15 not in I else 15
    t=dict(zip(masks,g[4:6]))
    for i in blocks:
        i1,i2=ang[i]
        t[(1<<i1)+(1<<i2)]=g[i+7]
    t[base]=1
    def w(i,j):
        return sum(v for m,v in t.items()if (m>>i)&1 and (m>>j)&1)
    b,p,q,m,n,l=[w(i,j)for i,j in combinations(range(4),2)]
    D2=p*x+m*y+l*s;D3=q*x+n*y+l*r
    U=D2*D3-l*l*r*s
    F=b*U+p*m*r*D3+q*n*s*D2+(p*n+q*m)*l*r*s
    # edge 01 and all paths joining 0 to 1, completed to a spanning tree
    return U,F,t

def fac(T):
    return [tuple((str(u),int(k))for u,k in v.factor()[1])for v in T]

def norm(p):
    if not p:return None
    return p if p.leading_coefficient()>0 else -p
@lru_cache(None)
def factors_key(k):
    p=ring().from_dict(dict(k))
    return tuple(fkey(norm(u))for u,e in p.factor()[1] if len(u)>1)
def fkey(p):return tuple((tuple(map(int,m)),int(c))for m,c in p.terms())
@lru_cache(None)
def pp(k):return ring().from_dict(dict(k))
def getset(L):
    return frozenset(t for p in L if p for t in factors_key(fkey(p)))
@lru_cache(None)
def deg(f):
    return tuple(max(e[i]for e,v in f)for i in range(len(f[0][0])))
@lru_cache(None)
def split(f,i):
    a=pp(f)
    x=a.context().gens()[i]
    b=a.derivative(i)
    return b,a-x*b
@lru_cache(None)
def reduce1(keys,i):
    active=[f for f in keys if deg(f)[i]]
    passive=keys-set(active)
    if any(deg(f)[i]>1 for f in active):return None
    P=[split(f,i)for f in active];T=[i for p in P for i in p]
    for (a,b),(c,d)in combinations(P,2):T.append(a*d-b*c)
    return passive|getset(T)
def order(keys,modes,lim=55):
    if not modes:return [],keys
    valid=[]
    for i in modes:
        if all(deg(k)[i]<=1 for k in keys):
            r=reduce1(keys,i)
            if len(r)<=lim:valid.append((len(r),i,r))
    for _,i,r in sorted(valid):
        p,v=order(r,modes-{i},lim)
        if p is not None:return [i]+p,v
    return None,keys
