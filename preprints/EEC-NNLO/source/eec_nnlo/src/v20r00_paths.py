"""Inspect the leading signs for all factorized linear paths."""
from v20r00_chart import *

@lru_cache(20000)
def tops(K,avail):
    if not avail:return [((),(),())]if not K else []
    opt=[]
    for j in avail:
        R=reduce1(K,j)
        if R is None or len(R)>20:continue
        rows=tuple(split(k,j)for k in K if deg(k)[j])
        if len(rows)>6:continue
        for rest,cost,sig in tops(R,tuple(i for i in avail if j!=i)):
            values=tuple(sorted(set(c for L in flags(rows,rest)for i,c in L)))
            weights=(len(rows),)+cost
            path=(j,)+rest
            opt.append((path,weights,(values,)+sig))
    def score(r):
        path,cost,sig=r
        return sum(z!=(1,)for z in sig[:-1]),prod(cost),sum(prod(cost[:i])for i in range(len(cost))),cost
    return sorted(opt,key=score)[:50]
def candidates(i):
    N,E=list(groups())[i]
    W=[]
    for p in range(len(N)):
        D,_,_=setup(N,E,p)
        K=frozenset(k for k in D if len(k)>1)
        for path,cost,sig in tops(K,tuple(range(len(N)+2))):
            W.append((sum(q!=(1,)for q in sig[:-1]),prod(cost),cost,p,path,sig))
    return sorted(W)

if __name__=='__main__':
    import sys
    for t in sys.argv[1:]:
        i=int(t);N,E=list(groups())[i]
        O=candidates(i)
        print('plan',i,N,E,best(N,E),len(O),flush=True)
        for q in O[:3]:print(q)
        if not O:continue
        h,p,shape,piv,path,sig=O[0]
        D,_,_=setup(N,E,piv)
        K=frozenset(k for k in D if len(k)>1)
        for j in path:
            print(j,' | '.join(str(pp(k))for k in K if deg(k)[j]))
            K=reduce1(K,j)
