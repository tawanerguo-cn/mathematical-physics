"""Combine partial fractions before multiplying matrix coefficients."""
from collections import defaultdict
from functools import lru_cache
from flint import fmpq_mpoly_ctx as Ctx
from v20rayform import Q,fkey,ring,Set,plus,power,mul,Mat,comb
from v20jseven_forward import add
def packed(A,L,R,show=False):
    Js=L.order[1:]
    assert len(Js)>0
    K=R.y
    ctx=Ctx.get(tuple('g'+str(i)for i in Js)+('component',))
    axis=[K.lookup[fkey(ring().gens()[j])]for j in Js]
    def cast(f):
        t=defaultdict(int)
        for u,c in f:t[tuple(u[j]for j in Js)+(0,)]+=c
        return ctx.from_dict(dict(t))
    polis=[cast(f)for f in K.keys]
    one=ctx.constant(1)
    assert all(polis)
    @lru_cache(None)
    def single(j,n):
        assert n>0
        return polis[j]**n
    def lift(u,base):
        W=one
        for i,(e,h)in enumerate(zip(u,base)):
            if e!=h:W*=single(i,e-h)
        return W
    def cancel(lo,z):
        if not z:return K.one[1],z
        lo=list(lo)
        for i,f in enumerate(polis):
            if i in axis or len(f)<2:continue
            while lo[i]<0:
                v,r=divmod(z,f)
                if r:break
                lo[i]+=1;z=v
        return tuple(lo),z
    def sum0(parts):
        if not parts:return (K.one[1],ctx.constant(0))
        if len(parts)==1:return parts[0]
        lo=tuple(map(min,zip(*(p for p,g in parts))))
        z=sum((w*lift(p,lo) for p,w in parts),ctx.constant(0))
        return cancel(lo,z)
    def taylor(d,i,n,inf=False):
        # T stores (vector of factored powers, polynomial).
        T=[(K.one[1],one)]
        for j,t in enumerate(d):
            if not t or j==i:continue
            T1=[[]for _ in range(n+1)]
            for l in range((n if t<0 else min(n,t))+1):
                c,v=power(R.delta[i,j],l if inf else t-l)
                c*=comb(t,l)if t>=0 else (-1)**l*comb(l-t-1,l)
                for k,(p,g)in enumerate(T[:n+1-l]):
                    if g:T1[k+l].append((plus(p,v),g*c))
            T=list(map(sum0,T1))
        for k,(x,p)in enumerate(T):
            if p:yield (i,n-k if inf else k-n-1),x,p
    zero=ctx.constant(0)
    def fold(B):
        lo=tuple(map(min,zip(*(p for p,g,v in B))))
        ranges=[len(set(h))for h in zip(*(p for p,g,v in B))]
        seq=sorted((i for i,c in enumerate(ranges)if c>1),key=lambda i:(-len(polis[i]),ranges[i]))
        def recur(t,parts):
            if t==len(seq):return sum((g*v for p,g,v in parts),zero)
            j=seq[t]
            buckets=defaultdict(list)
            for row in parts:buckets[row[0][j]].append(row)
            z=zero
            prev=max(buckets)
            for e in sorted(buckets,reverse=True):
                if z and prev!=e:z*=single(j,prev-e)
                z+=recur(t+1,buckets[e])
                prev=e
            if z and prev!=lo[j]:z*=single(j,prev-lo[j])
            return z
        return cancel(lo,recur(0,B))
    blocks=defaultdict(list)
    V=next(iter(A.values()))
    nr,nc=V.nrows(),V.ncols()
    for y,h in A.items():
        d=tuple(y[i]if i is not None else 0 for i in R.act)
        x=[0]*K.n
        for i,j in R.hold:x[j]=y[i]
        blocks[d].append((tuple(x),h))
    if show:print('Horner blocks',L.n,len(A),len(blocks),flush=True)
    terms=defaultdict(list)
    for d,arr in blocks.items():
        lo=tuple(map(min,zip(*(p for p,h in arr))))
        G=defaultdict(dict)
        for e,h in arr:
            w=tuple(e[i]-lo[i]for i in axis)
            t=list(e)
            for i in axis:t[i]=lo[i]
            B=G[tuple(t)]
            for i,row in enumerate(h.tolist()):
                for j,c in enumerate(row):
                    if c:B[w+(i*nc+j,)]=c
        g=sum((ctx.from_dict(k)*lift(t,lo) for t,k in G.items()),ctx.constant(0))
        if not g:continue
        P=Q(1),lo
        for x,v in zip(d,R.powers):
            if x:P=mul(P,power(v,x))
        c,shift=P
        A0=[(i,-t-1,False) for i,t in enumerate(d)if t<0]
        if sum(d)>=0:A0.append((0,sum(d),True))
        for i,n,inf in A0:
            for key,x,U in taylor(d,i,n,inf):
                terms[key].append((plus(shift,x),g,U*c))
    T=defaultdict(dict)
    if show:print('Laurent partials',len(terms),sum(map(len,terms.values())),flush=True)
    for key in list(terms):
        Y=terms.pop(key)
        lo,U=fold(Y)
        y=T[key]
        for m,a in U.terms():
            k=list(lo)
            for j,w in zip(axis,m):k[j]+=int(w)
            r,s=divmod(int(m[-1]),nc)
            v=tuple(k)
            if v not in y:y[v]=Mat(nr,nc)
            y[v][r,s]=a
    return T

def strong(A,L,cap,nc,show=False):
    import v20rfsplit as rf
    from unittest.mock import patch
    with patch.object(rf,'packsplit',packed):
        return rf.strong(A,L,cap,nc,show)
