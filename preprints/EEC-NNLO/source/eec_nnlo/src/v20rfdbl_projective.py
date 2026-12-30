"""Projective Horner collection of a full b-vector before the next ray split."""
from v20rayform import Set,ring,fkey,Mat,Q
from flint import fmpq_mpoly_ctx as Ring
from collections import defaultdict
from functools import lru_cache
from time import monotonic

def compact(T,D,order,show=False):
    """Only one homogeneous energy remains outside order and is set to one."""
    start=monotonic()
    K=Set(D)
    axes=[K.lookup[fkey(ring().gens()[j])]for j in order]
    C=Ring.get(tuple('r'+str(i)for i in order)+('component',))
    zero=C.constant(0);one=C.constant(1)
    def convert(f):
        w=defaultdict(int)
        for m,n in f:w[tuple(m[j]for j in order)+(0,)]+=n
        return C.from_dict(dict(w))
    fs=[convert(f)for f in K.keys]
    assert all(fs)
    v=next(iter(T.values()));p,q=v.nrows(),v.ncols()
    lo=list(map(min,zip(*T)))
    extra=[i for i,f in enumerate(fs)if i not in axes and f!=one]
    seed=defaultdict(list)
    for key,v in T.items():
        el=tuple(key[i]-lo[i] for i in extra)
        seed[el].append((tuple(key[i]-lo[i]for i in axes),v))
    # Eliminate sparse spectator powers in a nested Horner scheme.
    @lru_cache(None)
    def fp(j,k):return fs[extra[j]]**k
    def collect(S,J):
        if not J:
            data={}
            for el in S:
                for u,M in seed.pop(el):
                    for i,row in enumerate(M.tolist()):
                        for j,m in enumerate(row):
                            if m:
                                w=u+(q*i+j,)
                                if w in data:data[w]+=m
                                else:data[w]=m
            return C.from_dict(data)
        k=min(J,key=lambda i:len({s[i]for s in S}))
        by=defaultdict(list)
        for a in S:by[a[k]].append(a)
        rem=J-{k}
        v=C.constant(0);last=max(by)
        for n in sorted(by,reverse=True):
            if v:v*=fp(k,last-n)
            v+=collect(by[n],rem)
            last=n
        return v*fp(k,last)if last and v else v
    if show:print('horner',len(T),len(seed),len(extra),flush=True)
    X=collect(list(seed),set(range(len(extra))))
    fp.cache_clear()
    if not X:return {}
    if show:print('polynomial',len(X),round(monotonic()-start,1),flush=True)
    for i in extra:
        while lo[i]<0:
            y,r=divmod(X,fs[i])
            if r:break
            X=y;lo[i]+=1
    W={}
    for u,v in X.terms():
        a=lo[:]
        for i,k in zip(axes,u):a[i]+=int(k)
        t=tuple(a)
        if t not in W:W[t]=Mat(p,q)
        i,j=divmod(int(u[-1]),q)
        W[t][i,j]=v
    if show:print('contracted',len(W),round(monotonic()-start,1),flush=True)
    return W

