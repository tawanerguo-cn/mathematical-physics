"""Block coefficient version of the numerator-side Taylor recurrence."""
from v20jseven_forward import gauge as narrow,add
from v20jseven_split import split
from v20raypush import jump,Reduction,Q,defaultdict,power,plus


def fast(A,L,cap,w,report=False,repack=False):
    b=jump(w,cap*w)
    R=Reduction(L,cap-1)
    if repack:
        from v20rffin_reduce import direct
        R.frac=direct(R)
    terminal=len(L.order)==1
    if terminal:
        assert all(len(f)==1 and f[0][1]==1 for f in R.y.keys)
    def gauge(T,L):
        if repack and len(L.order)in (4,5) and len(T)>120:
            from v20penraw import compact
            return compact(T,L.outconn,L.order[1:])
        if not terminal:return narrow(T,L)
        if not T:return {}
        it=iter(T.values());y=sum(it,next(it))
        return {R.one[1]:y} if y else {}
    T=defaultdict(dict);W=defaultdict(dict);out={}
    end=[{},{}]
    if repack and L.s>=3 and (3<=len(L.order)<=4 and len(A)>250 or len(L.order)==5 and len(A)>1000):
        from v20rffin_reduce import project
        T=project(A,L,R,report)
    elif len(L.order)==2 and len(A)>15:
        T=split(A,L,R,report)
    else:
        for v,t in A.items():
            for i,n,(c,p)in R.split(v):add(T[i,n],p,t if c==1 else t*c)
            if len(T)>75:raise OverflowError(('pole orders',len(T)))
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
