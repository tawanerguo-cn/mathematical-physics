"""Factorized assembly of Taylor residues, adapted from v20rfsplit.packsplit.
Use a shared-product tree when combining all rows over a common denominator.
Every leaf is still the exact rational polynomial on the spectator axes.
"""
from collections import defaultdict
from functools import lru_cache
from flint import fmpq_mpoly_ctx as Ctx
from v20rayform import Q,fkey,ring,Set,plus,power,mul,Mat,comb
from v20jseven_forward import add
def packsplit(A,L,R,show=False):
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
    blocks=defaultdict(list)
    V=next(iter(A.values()))
    nr,nc=V.nrows(),V.ncols()
    for y,h in A.items():
        d=tuple(y[i]if i is not None else 0 for i in R.act)
        x=[0]*K.n
        for i,j in R.hold:x[j]=y[i]
        blocks[d].append((tuple(x),h))
    if show:print('packed blocks',L.n,len(A),len(blocks),flush=True)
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
    def factored(A):
        # Sum G*prod(polis[i]**e[i]). Pull out the most frequent nontrivial
        # factor while it is cheap. Combine bare monomial shifts in a single
        # product. This avoids multiplying large G by dense products of sums.
        if not A:return ctx.constant(0)
        used=[(sum(e[i]>0 for e,g in A),i)for i,f in enumerate(polis)if len(f)>1]
        count,i=max(used,default=(0,None))
        if not count:
            return sum((g*lift(e,K.one[1])for e,g in A),ctx.constant(0))
        yes=[];no=[]
        for e,g in A:
            if e[i]:
                y=list(e);y[i]-=1
                yes.append((tuple(y),g))
            else:no.append((e,g))
        return factored(yes)*polis[i]+factored(no)
    T=defaultdict(dict)
    for key in list(terms):
        Y=terms.pop(key)
        lo=tuple(map(min,zip(*(p for p,g,U in Y))))
        if sum(len(g)for p,g,v in Y)<700:
            U=sum((g*(v*lift(p,lo))for p,g,v in Y),ctx.constant(0))
        else:
            W=[]
            for p,g,v in Y:
                e=[a-b for a,b in zip(p,lo)]
                if len(v)>12:
                    for i,f in enumerate(polis):
                        if len(f)<2:continue
                        while len(v)>=len(f):
                            t,r=divmod(v,f)
                            if r:break
                            e[i]+=1;v=t
                if show and len(g)*len(v)>5000000:
                    print('Taylor product',key,len(g),len(v),flush=True)
                W.append((tuple(e),g*v))
            U=factored(W)
        lo,U=cancel(lo,U)
        y=T[key]
        for m,a in U.terms():
            k=list(lo)
            for j,w in zip(axis,m):k[j]+=int(w)
            r,s=divmod(int(m[-1]),nc)
            v=tuple(k)
            if v not in y:y[v]=Mat(nr,nc)
            y[v][r,s]=a
    return T


