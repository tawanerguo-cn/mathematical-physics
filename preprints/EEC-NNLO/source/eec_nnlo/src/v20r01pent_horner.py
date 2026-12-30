"""Collect the high-dimensional rational form before local branching.
A matrix entry is encoded by one spectator exponent, never multiplied
with another entry. Horner ordering keeps common polynomial factors out
of each partial sum for as long as possible."""
from collections import defaultdict
from flint import fmpq_mpoly_ctx as Ctx,fmpq_mat as Mat
from v20rayform import fkey,ring,Set
from time import monotonic
import psutil

def compress(A,D,order,show=True):
    st=monotonic()
    K=Set(D)
    axis=[K.lookup.get(fkey(ring().gens()[i]))for i in order]
    if None in axis:return A
    n=len(order)
    C=Ctx.get(tuple('a'+str(i)for i in range(n))+('entry',))
    v=next(iter(A.values()))
    nr,nc=v.nrows(),v.ncols()
    p=[]
    for k in K.keys:
        B=defaultdict(int)
        for d,c in k:B[tuple(int(d[i])for i in order)+(0,)]+=c
        p.append(C.from_dict(dict(B)))
    lo=list(map(min,zip(*A)));hi=list(map(max,zip(*A)))
    rest=sorted((i for i in range(K.n)if i not in axis and lo[i]!=hi[i]),
                key=lambda i:(len(p[i]),hi[i]-lo[i]),reverse=True)
    if not rest:return A
    terms=defaultdict(list)
    for k,h in A.items():
        terms[tuple(k[i]for i in rest)].append((tuple(k[i]-lo[i]for i in axis),h))
    if show:print('fold',n,len(A),len(terms),len(rest),round(monotonic()-st,2),flush=True)
    def rec(t,parts):
        if t==len(rest):
            assert len(parts)==1
            X={}
            for d,h in parts[0][1]:
                for k,q in enumerate(h.entries()):
                    if q:X[d+(k,)]=q
            return C.from_dict(X)
        i=rest[t]
        groups=defaultdict(list)
        for k,x in parts:groups[k[t]].append((k,x))
        z=C.constant(0);last=max(groups)
        for j in sorted(groups,reverse=True):
            if z and j!=last:z*=p[i]**(last-j)
            z+=rec(t+1,groups[j])
            last=j
        if z and last!=lo[i]:z*=p[i]**(last-lo[i])
        return z
    G=rec(0,list(terms.items()));del terms
    if not G:return {}
    for i,x in enumerate(p):
        if i in axis or len(x)<2:continue
        while lo[i]<0:
            q,r=divmod(G,x)
            if r:break
            lo[i]+=1;G=q
    H={}
    for e,v in G.terms():
        d=lo.copy()
        for i,j in zip(axis,e):d[i]+=int(j)
        k=tuple(d)
        if k not in H:H[k]=Mat(nr,nc)
        i,j=divmod(int(e[-1]),nc)
        H[k][i,j]=v
    if show:print('folded',n,len(G),len(H),psutil.Process().memory_info().rss//1048576,round(monotonic()-st,2),flush=True)
    return H
