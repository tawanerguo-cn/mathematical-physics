"""Intersect exact resultants from different valid projection orders."""
from v20rfseven_guard import install
if __name__=='__main__':install(930)
from v20rad4 import *
def zpoly(t):
    d=len(t)-1
    v=[0]*(d+1)
    for i,c in enumerate(t):
        for j in range(d-i+1):v[i+j]+=c*comb(d-i,j)*(-1)**j
    while v and not v[-1]:v.pop()
    return tuple(v)
def admissible(v):
    return len(v)<2 or v in ((1,-1),(1,1),(1,-1,1),(1,1,1))or abs(v[0])>=sum(map(abs,v[1:]))
def minimal(orderinfo,good=admissible):
    choices=[];T=None
    for data in orderinfo:
        v=set(t for t in data[-1]if not good(t))
        q=v if T is None else T&v
        if T is None or len(q)<len(T):choices.append(data);T=q
        if not T:break
    return T,choices
def enumerateX(cut,e,m,bound=18):
    K,ax=seed(cut,e,m)
    for p,t in paths(K,ax,bound):
        yield ('m',p,tuple(sorted(zpoly(v)for v in t if len(zpoly(v))>1)))
def enumerate4(e,kset=(0,1,2,3,4),bound=20):
    for k in kset:
        K=model(k,e)
        for p,t in paths(K,(1,2,3,4),bound):yield (k,p,t)
def probe(cut,ids=(),bound=20):
    from itertools import chain
    tm=time.monotonic()
    stats=Counter()
    for i,(e,m,_)in enumerate(getlines('M'+cut)):
        if ids and i not in ids:continue
        T,choices=minimal(chain(enumerateX(cut,e,m,bound),enumerate4(e)if cut=='UV'else ()))
        stats[None if T is None else tuple(sorted(T))]+=1
        if cut=='UV'or T is None or T:print(i,e,round(time.monotonic()-tm,2),T,[(a,b)for a,b,t in choices],flush=True)
    print(stats)
if __name__=='__main__':probe(sys.argv[1],list(map(int,sys.argv[2:])))

