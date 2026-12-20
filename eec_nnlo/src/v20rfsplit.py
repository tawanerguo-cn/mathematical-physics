"""Combine partial fractions before multiplying matrix coefficients."""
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
    T=defaultdict(dict)
    for key in list(terms):
        Y=terms.pop(key)
        lo=tuple(map(min,zip(*(p for p,g,U in Y))))
        U=ctx.constant(0)
        for p,g,v in Y:
            U+=g*(v*lift(p,lo))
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

"""Block coefficient version of the numerator-side Taylor recurrence."""
from v20jseven_forward import add
from v20jseven_split import split
from v20raypush import jump,Reduction,Q,defaultdict,power,plus


def strong(A,L,cap,w,report=False,limit=4):
    from v20rfpush import gaugeplus as narrow
    b=jump(w,cap*w)
    R=Reduction(L,cap-1)
    terminal=len(L.order)==1
    if terminal:
        assert all(len(f)==1 and f[0][1]==1 for f in R.y.keys)
    def gauge(T,L):
        if not terminal:return narrow(T,L)
        if not T:return {}
        it=iter(T.values());y=sum(it,next(it))
        return {R.one[1]:y} if y else {}
    T=defaultdict(dict);W=defaultdict(dict);out={}
    end=[{},{}]
    if (3<=len(L.order)<=limit and len(A)>60) or (len(L.order)==2 and (L.n>=20 or len(A)>180) and len(A)>15):
        T=packsplit(A,L,R,report)
    elif len(L.order)==2 and len(A)>15:
        T=split(A,L,R,report)
    else:
        for v,t in A.items():
            for i,n,(c,p)in R.split(v):add(T[i,n],p,t if c==1 else t*c)
            if len(T)>(300 if terminal else 75):raise OverflowError(('pole orders',len(T)))
    if report:print('left split',L.n,sum(map(len,T.values())),flush=True)
    def solve(t,m,M):
        z=t*Q(1,m);g=z
        if not M:return g
        for j in range(1,cap):
            z=b*z
            if not z:break
            z=z*M*Q(-1,m)
            if not z:break
            g=g+z
        return g
    while T:
        i,n=max(T,key=lambda q:abs(q[1]+1))
        items=gauge(T.pop((i,n)),L)
        if n==-1:
            for p,y in items.items():
                if y:add(out,p,y*R.E[i])
            continue
        m=n+1
        terms=[]
        if i:
            assert n<-1
            factor,dp=power(R.delta[0,i],m)
        for j,M in enumerate(L.M):
            if i==j or not M:continue
            d=[0]*L.s;d[i]=m;d[j]=-1
            tmp=[]
            for a,u,(c,r)in R.frac(tuple(d)):
                if (a,u)==(i,n):
                    assert n>=0 and c==1 and not any(r)
                    continue
                assert abs(u+1)<abs(m)
                tmp.append((a,u,-c,r))
            if tmp:terms.append((M,tmp))
        for p,y in items.items():
            if not y:continue
            g=solve(b*y,m,L.right if n>=0 else L.M[i])
            if not g:continue
            if i:add(end[0],plus(p,dp),-g*factor)
            elif n<0:add(W[0,-m,0],p,-g)
            else:add(W[1,m,0],p,g)
            for M,tmp in terms:
                z=g*M
                if not z:continue
                for a,u,c,r in tmp:add(T[a,u],plus(p,r),z*c)
    if report:print('left boundary',sum(map(len,W.values())),flush=True)
    while W:
        e,d,r=max(W,key=lambda a:(a[1],-a[2]))
        terms=W.pop((e,d,r))
        if r>=(L.r1 if e else L.r0) or r>=cap:continue
        terms=gauge(terms,L)
        X=-L.right if e else L.left
        ds={j:[power(R.delta[j,0],k if e else -k)for k in range(1,d+1)]for j in range(1,L.s)}
        for p,y in terms.items():
            if not y:continue
            if not d:
                for _ in range(r):y=b*y*X
                add(end[e],p,y)
                continue
            g=solve(y,d,-X)
            add(W[e,d,r+1],p,-g)
            for j in range(1,L.s):
                z=(b*g)*L.M[j]
                if not z:continue
                for k,(c,f)in enumerate(ds[j],1):add(W[e,d-k,r],plus(p,f),-z*c)
    for e,M in enumerate((R.H0,R.H1)):
        if M:
            for p,y in end[e].items():
                if y:add(out,p,y*M)
    R.frac.cache_clear()
    return gauge({k:v for k,v in out.items()if v},L)
