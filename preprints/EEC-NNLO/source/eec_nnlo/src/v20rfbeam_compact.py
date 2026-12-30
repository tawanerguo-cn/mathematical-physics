"""Fix the omitted energy gauge, collect integer powers across all components."""
from flint import fmpq_mpoly_ctx as Context
from v20rayform import Set,Mat,fkey,ring
from collections import defaultdict

def compact(T,D,order):
    if not T:return T
    if len(T)<80:
        from v20penraw import compact as base
        return base(T,D,order)
    K=Set(D)
    axes=[K.lookup.get(fkey(ring().gens()[i]))for i in order]
    if None in axes:return T
    non=[i for i in range(K.n)if i not in axes]
    lo=tuple(map(min,zip(*T)))
    ctx=Context.get(tuple('q'+str(j)for j in order)+('a',))
    factors={}
    for j in non:
        G=defaultdict(int)
        for e,c in K.keys[j]:G[tuple(e[i]for i in order)+(0,)]+=c
        factors[j]=ctx.from_dict(dict(G))
        if not factors[j]:return T
    # Lower each non-coordinate power, in order of increasing range.
    # Group the current polynomial rows by the powers not yet eliminated.
    groups=defaultdict(list)
    for k,h in T.items():
        if h:groups[tuple(k[i]-lo[i]for i in non)].append((tuple(k[i]-lo[i]for i in axes),h))
    if not groups:return {}
    M=next(iter(T.values()))
    nr,nc=M.nrows(),M.ncols()
    G={}
    for t,A in groups.items():
        w={};chunks={}
        def deposit():
            q=ctx.from_dict(w)
            w.clear()
            i=0
            while i in chunks:
                q=q+chunks.pop(i)
                i+=1
            chunks[i]=q
        for e,h in A:
            for i,v in enumerate(h.tolist()):
                for j,c in enumerate(v):
                    if c:w[e+(i*nc+j,)]=c
            if len(w)>=8192:deposit()
        if w:deposit()
        G[t]=sum(chunks.values(),ctx.constant(0))
        chunks.clear()
    keys=sorted(range(len(non)),key=lambda j:(len(factors[non[j]]),max(w[j]for w in G)))
    for j in keys:
        f=factors[non[j]]
        by=defaultdict(dict)
        for t,H in G.items():by[(*t[:j],0,*t[j+1:])][t[j]]=H
        G={}
        for t,L in by.items():
            last=max(L)
            y=L.pop(last)
            for a in range(last-1,-1,-1):
                y=y*f
                if a in L:y+=L[a]
            if y:G[t]=y
        if not G:return {}
        if sum(len(t)for t in G.values())>max(850000,len(T)*nr*nc):return T
    Y,=G.values()
    if len(Y)>=len(T)*nr*nc:return T
    out={}
    for e,c in Y.terms():
        k=list(lo)
        for i,u in zip(axes,e):k[i]+=int(u)
        w=tuple(k)
        r,s=divmod(int(e[-1]),nc)
        if w not in out:
            if len(out)>=len(T)-1:return T
            out[w]=Mat(nr,nc)
        out[w][r,s]=c
    return out

