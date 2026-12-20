"""Batched Laurent-polynomial transport.  The first elimination keeps the
other factors formal, subsequent steps collect polynomials on active axes."""
from collections import defaultdict
from functools import lru_cache
from flint import fmpq_mpoly_ctx as Ctx
from v20rayform import Reduction,power,plus,mul,Mat,Q,fkey,ring

def front(A,L,cap,w,show=False,physical=True):
    nr=cap*w
    R=Reduction(L,cap-1)
    dim=R.y.n
    ctx=Ctx.get(tuple('v'+str(i)for i in range(dim)))
    formal=ctx
    if physical:
        Js=L.order[1:]
        axis=[R.y.lookup[fkey(ring().gens()[j])]for j in Js]
        ctx=Ctx.get(tuple('s'+str(i)for i in Js))
        factors=[]
        for f in R.y.keys:
            D=defaultdict(int)
            for u,c in f:D[tuple(u[j]for j in Js)]+=c
            factors.append(ctx.from_dict(dict(D)))
        assert all(factors)
    def shift(v,a):return tuple(x-y for x,y in zip(v,a))
    @lru_cache(20000)
    def monomial(d):
        if physical:
            z=ctx.constant(1)
            for f,a in zip(factors,d):
                if a:z*=f**a
            return z
        return ctx.from_dict({d:1})
    z=ctx.constant(0)
    def add(target,label,v,T,t=1):
        if not T or not t:return
        if label not in target:
            target[label]=v,(T if t==1 else {k:x*t for k,x in T.items()})
            return
        a,H=target[label]
        low=tuple(map(min,v,a))
        f=monomial(shift(a,low))if a!=low else None
        k=monomial(shift(v,low))if v!=low else None
        if f is not None:D={j:x*f for j,x in H.items()}
        else:D=dict(H)
        if k is not None:k=k*t
        for j,x in T.items():
            h=x*k if k is not None else x*t
            D[j]=D[j]+h if j in D else h
        target[label]=low,{j:x for j,x in D.items()if x}

    def right(T,H,offset=0,scale=1):
        X={}
        for (i,j),g in T.items():
            if i+offset>=nr:continue
            for l in range(H.ncols()):
                u=H[j,l]
                if not u:continue
                label=i+offset,l
                h=g*(scale*u)
                X[label]=X[label]+h if label in X else h
        return {j:x for j,x in X.items()if x}

    def solve(T,m,M):
        v={(i+w,j):h*Q(1,m)for (i,j),h in T.items()if i+w<nr}
        G=dict(v)
        if not M:return G
        for _ in range(cap-2):
            v=right(v,M,w,Q(-1,m))
            if not v:break
            for k,h in v.items():G[k]=G[k]+h if k in G else h
        return {j:x for j,x in G.items()if x}

    groups=defaultdict(list)
    for d,V in A.items():
        a=tuple(d[j]if j is not None else 0 for j in R.act)
        p=[0]*dim
        for i,j in R.hold:p[j]=d[i]
        groups[a].append((tuple(p),V))
    T={};out={}
    for a,G in groups.items():
        lo=tuple(map(min,zip(*(p for p,V in G))))
        Z=defaultdict(dict)
        masks=defaultdict(lambda:defaultdict(dict))
        for e,V in G:
            d=shift(e,lo)
            if physical:
                powers=tuple(d[t]for t in axis)
                mask=list(d)
                for t in axis:mask[t]=0
                target=masks[tuple(mask)]
            else:powers=d;target=Z
            for i,row in enumerate(V.tolist()):
                for j,x in enumerate(row):
                    if x:target[i,j][powers]=x
        if physical:
            W={}
            for mask,V0 in masks.items():
                u=monomial(mask)
                for k,v in V0.items():
                    g=ctx.from_dict(v)*u
                    W[k]=W[k]+g if k in W else g
        else:W={k:formal.from_dict(v)for k,v in Z.items()}
        e=Q(1),lo
        for i,v in zip(a,R.powers):
            if i:e=mul(e,power(v,i))
        grouped=defaultdict(list)
        for i,n,u in R.frac(a):grouped[i,n].append(mul(e,u))
        for key,vals in grouped.items():
            if len(vals)==1:
                h,r=vals[0];add(T,key,r,W,h)
                continue
            v0=tuple(map(min,zip(*(p for z0,p in vals))))
            cg=sum((monomial(shift(p,v0))*val for val,p in vals),z)
            if cg:add(T,key,v0,{k:y*cg for k,y in W.items()})
    if show:print('root blocks',len(groups),len(T),sum(len(x)for u,Y in T.values()for x in Y.values()),flush=True)
    while T:
        i,n=max(T,key=lambda k:abs(k[1]+1))
        a,G=T.pop((i,n))
        if n==-1:
            add(out,0,a,right(G,R.E[i]))
            continue
        m=n+1
        X=solve(G,m,L.right if n>=0 else L.M[i])
        if not X:continue
        if i:
            c,v=power(R.delta[0,i],m)
            add(out,0,plus(a,v),right(X,R.H0),-c)
        else:
            for (v,p),H in R.ends(n>=0,abs(m),0).items():
                add(out,0,plus(a,v),right(X,H,p*w),1 if n>=0 else -1)
        for j,F in enumerate(L.M):
            if i==j or not F:continue
            Y=right(X,F)
            if not Y:continue
            d=[0]*R.s;d[i]=m;d[j]=-1
            for aa,nn,(c,v)in R.frac(tuple(d)):
                if (aa,nn)==(i,n):
                    assert n>=0 and c==1 and not any(v)
                    continue
                add(T,(aa,nn),plus(a,v),Y,-c)
    if not out:return {}
    d,W=out[0]
    if physical and W:
        powers=list(d)
        for j,factor in enumerate(factors):
            if j in axis or len(factor)<2:continue
            while powers[j]<0:
                reduced={}
                for k,T0 in W.items():
                    s,left=divmod(T0,factor)
                    if left:break
                    reduced[k]=s
                if len(reduced)!=len(W):break
                W=reduced;powers[j]+=1
        d=tuple(powers)
    H={}
    for (i,j),g in W.items():
        for p,v in g.terms():
            if physical:
                key=list(d)
                for t,y in zip(axis,p):key[t]+=int(y)
                u=tuple(key)
            else:u=tuple(int(y)+x for x,y in zip(d,p))
            if u not in H:H[u]=Mat(nr,L.E.ncols())
            H[u][i,j]=v
    R.frac.cache_clear();R.ends.cache_clear();R.red.cache_clear()
    monomial.cache_clear()
    return H
