"""Taylor expansion of a shared numerator at a root, before shifting the other poles."""
from v20rayform import Q,fkey,ring,plus,power,mul,Mat
from v20rfsplit import packsplit
from v20hard import _private
from v20rfseven_guard import usage
from flint import fmpq_mpoly_ctx as Ctx
from flint.utils.flint_exceptions import DomainError
from functools import lru_cache
from collections import defaultdict
from math import comb
import time
from math import prod

def identity(A,T,R,nr,nc,point):
    # Evaluate the unsplit input and all split terms before any IBP matrix action.
    def values(K):
        return tuple(sum(Q(c)*prod(point[j]**u for j,u in enumerate(d)if u)
                       for d,c in f)for f in K.keys)
    def sub(table,arr):
        @lru_cache(None)
        def power_at(i,n):return arr[i]**n
        ans=Mat(nr,nc)
        for d,H in table.items():
            w=prod(power_at(i,n)for i,n in enumerate(d)if n)
            ans+=H*w
        return ans
    X,Y=values(R.x),values(R.y)
    s=sub(A,X)
    h=Mat(nr,nc)
    for (i,n),V in T.items():
        a,u=R.powers[i]
        w=X[R.act[i]]/(a*prod(y**k for y,k in zip(Y,u)if k))
        h+=sub(V,Y)*w**n
    assert s==h,('Taylor partial fractions',R.L.j)

def partition(A,L,R,show=False):
    """When whole-vector polynomial products are too large, split Taylor rows."""
    nr,nc=next(iter(A.values())).nrows(),L.n
    if len(A)*nr*nc<900000:
        return packsplit(A,L,R,show)
    from v20ray import rows
    width=max(1,min(nr,440000//(len(A)*nc)))
    T=defaultdict(dict)
    for i in range(0,nr,width):
        block=range(i,min(nr,i+width))
        B={k:q for k,v in A.items()if(q:=rows(v,block))}
        if not B:continue
        t=packsplit(B,L,R,show)
        del B
        for root,V in t.items():
            U=T[root]
            for k,G in V.items():
                if k not in U:U[k]=Mat(nr,nc)
                W=U[k]
                for a,x in enumerate(block):
                    for j in range(nc):
                        if G[a,j]:W[x,j]=G[a,j]
        del t
        if show:print('Taylor rows',max(block)+1,nr,sum(map(len,T.values())),usage(),flush=True)
    identity(A,T,R,nr,nc,tuple(Q(k+2,k+3)for k in range(12)))
    return T

def sparse(A,L,R,show=False):
    nr,nc=next(iter(A.values())).nrows(),L.n
    rem=L.order[1:];K=R.y
    late=tuple(K.lookup[fkey(ring().gens()[i])]for i in rem)
    low=tuple(map(min,zip(*A)));high=tuple(map(max,zip(*A)))
    if R.act[0] is None:return partition(A,L,R,show)
    if any(k is not None and high[k]!=low[k] for k in R.act[1:]) or any(
          high[i]!=low[i] for i,j in R.hold if j not in late):
        return partition(A,L,R,show)
    begin=time.monotonic()
    def log(*args):
        if show:print('horner',*args,tuple(map(int,usage())),round(time.monotonic()-begin,2),flush=True)
    d=tuple(low[k]if k is not None else 0 for k in R.act)
    deg=high[R.act[0]]-low[R.act[0]]
    if max(d[1:])>0:return partition(A,L,R,show)
    log(len(A),nr,nc,deg,d)
    C=Ctx.get(tuple('g'+str(i)for i in rem)+('w',))
    one=C.constant(1);zero=C.constant(0)
    def cast(f):
        tbl=defaultdict(int)
        for u,c in f:tbl[tuple(u[j]for j in rem)+(0,)]+=c
        return C.from_dict(dict(tbl))
    pol=[cast(f)for f in K.keys]
    @lru_cache(2048)
    def make(h):
        t=one
        for i,k in enumerate(h):
            if k:t*=pol[i]**k
        return t
    vec=[0]*K.n
    for i,j in R.hold:vec[j]=low[i]
    scale=Q(1),tuple(vec)
    for i,k in enumerate(d):
        if k:scale=mul(scale,power(R.powers[i],k))
    def add(terms):
        terms=[(u,v)for u,v in terms if v]
        if not terms:return K.one[1],zero
        if len(terms)==1:return terms[0]
        h=tuple(map(min,zip(*(u for u,v in terms))))
        P=zero
        for u,v in terms:
            if u==h:P+=v
            else:P+=v*make(tuple(a-b for a,b in zip(u,h)))
        return h,P
    def cancel(h,P):
        if not P:return h,P
        m=list(h)
        for i,n in enumerate(m):
            if n>=0 or i in late:continue
            while m[i]<0:
                try:v=P/pol[i]
                except DomainError:break
                P=v;m[i]+=1
        return tuple(m),P
    def move(t,d):
        h,P=t;q,e=d
        return plus(h,e),P*q
    def series(i,m,inf,T):
        u=scale
        if not inf:
            for j,k in enumerate(d):
                if j!=i and k:u=mul(u,power(R.delta[i,j],k))
        H=[]
        if inf:H=[move((K.one[1],T[deg-j]if j<=deg else zero),u)for j in range(m+1)]
        elif i==0:H=[move((K.one[1],T[j]if j<=deg else zero),u)for j in range(m+1)]
        else:
            q,r=R.delta[i,0]
            neg=tuple(max(-x,0)for x in r);pos=tuple(max(x,0)for x in r)
            N=make(pos)*q
            # One homogeneous Horner sweep computes all the required derivatives.
            # Coefficient h is multiplied by the same B^(degree-h) in every jet.
            Y=[zero]*(m+1)
            for h in range(deg,-1,-1):
                for j in range(min(m,deg-h),0,-1):
                    Y[j]=Y[j]*N+Y[j-1]
                Y[0]=Y[0]*N
                if T[h]:
                    V=make(tuple(x*(deg-h)for x in neg))
                    Y[0]+=T[h]*V
            for j,P in enumerate(Y):
                k=tuple(-x*(deg-j)for x in neg)
                H.append(cancel(*move((k,P),u)))
        for j,a in enumerate(d):
            if i==j or not a:continue
            V=[]
            for k in range(m+1):
                terms=[]
                for l in range(k+1):
                    if a>=0 and l>a:break
                    if not H[k-l][1]:continue
                    c0=comb(a,l)if a>=0 else (-1)**l*comb(l-a-1,l)
                    c,g=power(R.delta[i,j],l if inf else -l)
                    terms.append(move(H[k-l],(c*c0,g)))
                V.append(cancel(*add(terms)))
            H=V
        return H
    axis=[next(i for i,j in R.hold if j==k)for k in late]
    p0=R.act[0]
    # All scalar channels are independent until the subsequent matrix IBP.
    tab=defaultdict(dict)
    tasks=[(i,-a-1,False)for i,a in enumerate(d)if a<0]
    if sum(d)+deg>=0:tasks.append((0,sum(d)+deg,True))
    channels=list(range(nr*nc))
    size=max(1,min(len(channels),12,130000//max(1,len(A))))
    for idx in range(0,len(channels),size):
        group=channels[idx:idx+size]
        records=[{}for _ in range(deg+1)]
        entries=[divmod(l,nc)for l in group]
        for key,M in A.items():
            k=key[p0]-low[p0]
            v=tuple(key[i]-low[i]for i in axis)
            for entry,ab in enumerate(entries):
                q=M[ab]
                if q:records[k][v+(entry,)]=q
        T=[C.from_dict(U)if U else zero for U in records]
        del records
        if not any(T):continue
        for i,m,inf in tasks:
            V=series(i,m,inf,T)
            for q,(h,P)in enumerate(V):
                if not P:continue
                Y=tab[i,m-q if inf else q-m-1]
                for u,v in P.terms():
                    e=list(h)
                    for j,x in zip(late,u):e[j]+=int(x)
                    t=tuple(e);a0,b0=divmod(group[int(u[-1])],nc)
                    if t not in Y:Y[t]=Mat(nr,nc)
                    Y[t][a0,b0]+=v
        log('channels',idx+len(group),len(channels),'out',sum(map(len,tab.values())))
    make.cache_clear()
    identity(A,tab,R,nr,nc,tuple(Q(k+2,k+3)for k in range(12)))
    log('identity',nr*nc)
    return tab

def strong_fast(A,L,cap,w,show=True,high=False):
    m=_private('v20rfsplit')
    def consume(table,*args):
        if high:
            assert tuple(L.order)==(1,2,3,0) and L.n==4 and cap==6
            from v20rnags00 import work,atomic,store,restore,report,json
            tag='v20rnags00_70_2_0_beta4_ext_taylor'
            manifest=work/(tag+'.json')
            if manifest.exists():
                rows=json.loads(manifest.read_text(encoding='utf8'))
                out=defaultdict(dict)
                for i,n,size in rows:
                    if not size:continue
                    vals=restore(work/(tag+f'_{i}_{n}.gz'))
                    assert size==len(vals)
                    out[i,n]=vals
                identity(table,out,args[1],cap,L.n,tuple(Q(k+2,k+3)for k in range(12)))
            else:
                out=sparse(table,*args)
                rows=[]
                for (i,n),vals in out.items():
                    if vals:store(work/(tag+f'_{i}_{n}.gz'),vals)
                    rows.append([i,n,len(vals)])
                atomic(manifest,rows)
            report('Taylor cache',rows)
            table.clear()
            return out
        out=sparse(table,*args)
        # The matrix recurrence works on out only, so it need not retain the
        # full polynomial input after checking the partial fraction identity.
        table.clear()
        return out
    if high:
        from v20rnags00_second import second,Reduction
        R=Reduction(L,cap-1)
        T=consume(A,L,R,show)
        return second(T,L,R,cap)
    m.packsplit=consume
    return m.strong(A,L,cap,w,show,limit=5)

