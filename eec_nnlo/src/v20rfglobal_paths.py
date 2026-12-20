"""N-independent certificates for the Gaussian Schwinger chart and its single-triple rescaling."""
from v20rfseven_guard import install
if __name__=='__main__':install(800)
from v20rfglobal import *
from v20jetsch import scaled
from v20connection import flags
from functools import lru_cache
from fractions import Fraction
from math import prod
from itertools import permutations
def variants(k):
    I,p,J=k
    K,axes=data(k)
    yield 'gaussian',K,axes
    if len(I)==1:
        W=frozenset(f for f in scaled(I+(15,),p,J)if len(f)>1)
        yield 'rescaled',W,axes

@lru_cache(None)
def options(K,V,kind=0,gauge=(0,1,2,3)):
    if len(V)==1:return ()if V[0] in gauge and not K else None
    if kind==0 and any(any(y<0 for m,y in h)for h in K):return None
    opts=[]
    for a in V:
        U=tuple(j for j in V if j!=a)
        if not set(U).intersection(gauge):continue
        if any(deg(f)[a]>1 for f in K):continue
        W=reduce1(K,a)
        if W is None or len(W)>20:continue
        opts.append((len(W),a,W,U))
    for size,a,W,U in sorted(opts):
        A=options(W,U,kind,gauge)
        if A is not None:
            if kind<2:
                from v20connection import lead
                if any(abs(lead(u,A)[1])!=abs(lead(v,A)[1])for u,v in (split(f,a)for f in K if deg(f)[a])):continue
            return (a,)+A
    return None

def verify(K,A):
    out=[]
    from v20connection import lead
    for i,a in enumerate(A):
        V=A[i+1:]
        W=[f for f in K if deg(f)[a]]
        assert all(deg(f)[a]==1 for f in W)
        groups=defaultdict(set)
        for f in sorted(W):
            b,c=split(f,a)
            m,x=lead(b,V)
            n,y=lead(c,V)
            groups[tuple(j-k for j,k in zip(n,m))].add(str(Fraction(-y,x)))
        neg=[str(pp(f))for f in sorted(W) if any(v<0 for m,v in f)]
        out.append(dict(axis=a,roots=len(W),negative=neg,letters=sorted([sorted(v)for v in groups.values()])))
        K=reduce1(K,a)
    assert not K,display(K)
    return out
def plan(k):
    for kind in range(3):
        for chart,K,V in variants(k):
            A=options(K,V,kind)
            if A is not None:
                return dict(chart=chart,kind=kind,path=A,layers=verify(K,A))
def load():
    return json.loads((results/'v20rfglobal_masks.json').read_text(encoding='utf8'))
def allkeys():
    return {tuple(map(tuple,w[:3])):w[3]for w in load()['support']}
def run():
    T=allkeys()
    keys=read()
    R={}
    for i,k in enumerate(keys):
        q=plan(k)
        if q:
            R[i]=q
            print(i,q['chart'],q['kind'],q['path'],
                  [v['negative']for v in q['layers']if v['negative']],
                  set(t for v in q['layers']for w in v['letters']for t in w),flush=True)
        else:print(i,'-',k,flush=True)
    print(len(R),flush=True)
if __name__=='__main__':run()
