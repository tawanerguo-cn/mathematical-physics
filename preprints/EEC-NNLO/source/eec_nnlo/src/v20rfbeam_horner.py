"""Exact partial fraction by local Horner evaluation on the whole sum.

At each affine pole, expand in its local variable only up to order -1.
At infinity, use 1/x and retain through order 0. All other powers are
processed by multiplication and series division by a linear polynomial.
"""
from collections import defaultdict
from functools import lru_cache
from flint import fmpq_mpoly_ctx as Ctx
from v20rayform import Q,fkey,ring,plus,power,mul,Mat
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
    blocks=defaultdict(list)
    V=next(iter(A.values()))
    nr,nc=V.nrows(),V.ncols()
    for y,h in A.items():
        d=tuple(y[i]if i is not None else 0 for i in R.act)
        x=[0]*K.n
        for i,j in R.hold:x[j]=y[i]
        blocks[d].append((tuple(x),h))
    if show:print('packed blocks',L.n,len(A),len(blocks),flush=True)
    terms={}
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
        terms[d]=(shift,g*c)

    def factor(v,f):
        e,H=v
        c,q=f
        return plus(e,q),H*c if c!=1 else H
    def accum(t,j,u):
        if not u[1]:return
        if j not in t:t[j]=u;return
        e,A=t[j];f,B=u
        if e==f:
            v=A+B
            if v:t[j]=e,v
            else:del t[j]
            return
        w=tuple(map(min,zip(e,f)))
        def liftone(e,H):
            # Avoid forming a dense product before applying it.
            for j,(a,d)in enumerate(zip(e,w)):
                if a==d:continue
                if len(polis[j])==1:
                    H=H*single(j,a-d)
                else:
                    for _ in range(a-d):H=H*polis[j]
            return H
        v=liftone(e,A)+liftone(f,B)
        if v:t[j]=w,v
        else:del t[j]
    def divide(F,const,linear,last):
        if not F:return F
        U={}
        cinv=power(const,-1)
        neg=(-linear[0],linear[1])
        for j in range(min(F),last+1):
            if j in F:U[j]=F[j]
            if j-1 in U:accum(U,j,factor(U[j-1],neg))
            if j in U:U[j]=factor(U[j],cinv)
        return U
    def multiply(F,const,linear,last):
        U={}
        for j,v in F.items():
            accum(U,j,factor(v,const))
            if j<last:accum(U,j+1,factor(v,linear))
        return U
    def pole(i,inf):
        # Remove the power of the affine variable (or 1/x at infinity)
        # from each integer tuple. This already groups all its shifts.
        W=defaultdict(dict)
        last=0 if inf else -1
        for d,v in terms.items():
            n=-sum(d)if inf else d[i]
            if n>last:continue
            t=list(d);t[i]=0
            accum(W[tuple(t)],n,v)
        if not W:return {}
        active=set(range(L.s))-{i}
        while active:
            def drop(t,j):return (*t[:j],0,*t[j+1:])
            # Collapse equal spectator supports first.
            def cost(j):
                groups=defaultdict(list)
                for d in W:groups[drop(d,j)].append(d[j])
                ops=sum(max(a)-min(a)+abs(min(a))for a in groups.values())
                return len(groups),ops,j
            j=min(active,key=cost);active.remove(j)
            combined=defaultdict(dict)
            for d,H in W.items():combined[drop(d,j)][d[j]]=H
            W={}
            const,linear=(R.one,R.delta[i,j])if inf else (R.delta[i,j],R.one)
            for d,H in combined.items():
                top=max(H);low=min(H)
                F=H[top]
                for power0 in range(top-1,low-1,-1):
                    F=multiply(F,const,linear,last)
                    for n,v in H.get(power0,{}).items():accum(F,n,v)
                for _ in range(max(0,low)):F=multiply(F,const,linear,last)
                for _ in range(max(0,-low)):F=divide(F,const,linear,last)
                if F:W[d]=F
            if not W:return {}
        F,=W.values()
        return F
    T=defaultdict(dict)
    for i in range(L.s+1):
        inf=i==L.s
        for n,(lo,U)in pole(0 if inf else i,inf).items():
            key=(0,-n)if inf else (i,n)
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

