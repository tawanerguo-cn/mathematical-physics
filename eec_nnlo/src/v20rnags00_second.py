"""Second axis: matrix IBP over Q[remaining axes,b]/(b^cap), with exact divisibility."""
from collections import defaultdict
from functools import lru_cache
from math import prod
from flint import fmpq_mpoly_ctx as Ctx
from flint.utils.flint_exceptions import DomainError
from v20rayform import Mat,Q,fkey,ring,plus,power,Reduction
from v20rnags00 import report

def expected(T,L,R,N):
    """Independent matrix-valued partial-fraction recurrence at a point."""
    val=[]
    for f in R.y.keys:
        val.append(sum(Q(c)*prod(Q(j+2,j+5)**int(a)for j,a in enumerate(u)if a)for u,c in f))
    @lru_cache(None)
    def fac(j,a):return val[j]**a
    def scalar(e):return prod(fac(j,t)for j,t in enumerate(e)if t)
    def value(arr,cols):
        X=Mat(N,cols)
        for k,v in arr.items():X+=v*scalar(k)
        return X
    target=Mat(N,L.E.ncols())
    for (i,n),Y in sorted(T.items()):
        V=value(Y,L.n)
        coeff=defaultdict(lambda:Mat(L.n,L.E.ncols()))
        for (e,z),M in R.red(i,n).items():coeff[z]+=M*scalar(e)
        for z,P in coeff.items():
            if z>=N:continue
            W=V*P
            for a in range(N-z):
                for k in range(W.ncols()):target[a+z,k]+=W[a,k]
    R.red.cache_clear()
    def verify(Y):
        got=value(Y,L.E.ncols())
        assert target==got,('second axis',target,got)
        report('second axis point matched',target.nrows()*target.ncols())
    return verify

def second(T,L,R,cap):
    check=expected(T,L,R,cap)
    K=R.y;J=L.order[1:]
    C=Ctx.get(tuple('w'+str(i)for i in J)+('b',))
    axis=tuple(K.lookup[fkey(ring().gens()[i])]for i in J)
    def cast(f):
        t=defaultdict(int)
        for u,v in f:t[tuple(u[i]for i in J)+(0,)]+=v
        return C.from_dict(dict(t))
    F=[cast(f)for f in K.keys]
    b=C.gens()[-1];cut=b**cap;zero=C.constant(0)
    @lru_cache(200)
    def mon(x):return C.from_dict({x+(0,):1})
    def lift(V,p,h):
        if not V or p==h:return V
        z=tuple(p[j]-h[j]for j in axis)
        if any(z):V=V*mon(z)
        for j,t in enumerate(p):
            if j in axis or t==h[j]:continue
            for _ in range(t-h[j]):V=V*F[j]
        return V
    def join(parts):
        parts=[(h,V,q)for h,V,q in parts if q and any(V)]
        if not parts:return K.one[1],(zero,)*L.n
        h=tuple(map(min,zip(*(p for p,V,q in parts))))
        P=[zero]*len(parts[0][1])
        for p,V,q in parts:
            for j,v in enumerate(V):
                if v:P[j]=P[j]+lift(v,p,h)*q
        h=list(h)
        for j,t in enumerate(h):
            if j in axis or t>=0:continue
            while h[j]<0:
                try:W=[w/F[j]if w else w for w in P]
                except DomainError:break
                P=W;h[j]+=1
        return tuple(h),tuple(P)
    def encode(Y):
        h=tuple(map(min,zip(*Y)))
        B=defaultdict(lambda:[{}for _ in range(L.n)])
        for u,M in Y.items():
            z=tuple(u[i]-h[i]for i in axis)
            p=tuple(h[i]if i in axis else t for i,t in enumerate(u))
            V=B[p]
            for n,q in enumerate(M.entries()):
                if q:
                    k,j=divmod(n,L.n)
                    V[j][z+(k,)]=q
        parts=[]
        for p,D in B.items():
            parts.append((p,tuple(C.from_dict(v)if v else zero for v in D),1))
        return join(parts)
    def right(V,M):
        return tuple(sum((w*M[j,k]for j,w in enumerate(V)if w and M[j,k]),zero)
                     for k in range(M.ncols()))
    def shift(V,n):
        if not n:return V
        return tuple((v*(b**n))%cut if v else v for v in V)
    def regular(V,m,M):
        w=tuple(v*Q(1,m)for v in shift(V,1))
        g=w
        for _ in range(2,cap):
            if not M or not any(w):break
            w=tuple(v*Q(-1,m)for v in shift(right(w,M),1))
            g=tuple(p+q for p,q in zip(g,w))
        return g
    pending=defaultdict(list);out=[];end=[]
    while T:
        key,Y=T.popitem()
        if Y:
            u,V=encode(Y)
            pending[key].append((u,V,1))
    report('second encoded',len(pending))
    while pending:
        i,n=max(pending,key=lambda t:abs(t[1]+1))
        h,V=join(pending.pop((i,n)))
        if not any(V):continue
        report('residue',i,n,sum(map(len,V)))
        if n==-1:
            out.append((h,right(V,R.E[i]),1))
            continue
        m=n+1
        G=regular(V,m,L.right if n>=0 else L.M[i])
        if not any(G):continue
        if i:
            assert n<-1
            c,e=power(R.delta[0,i],m)
            end.append((plus(h,e),G,-c))
        else:
            for (e,k),M in R.ends(n>=0,abs(m),0).items():
                if k<cap and M:out.append((plus(h,e),right(shift(G,k),M),1 if n>=0 else -1))
        for j,M in enumerate(L.M):
            if j==i or not M:continue
            D=right(G,M)
            if not any(D):continue
            d=[0]*L.s;d[i]=m;d[j]=-1
            for a,u,(c,e)in R.frac(tuple(d)):
                if (a,u)==(i,n):
                    assert n>=0 and c==1 and not any(e)
                    continue
                assert abs(u+1)<abs(m)
                pending[a,u].append((plus(h,e),D,-c))
    if end and R.H0:
        h,Z=join(end);end.clear()
        out.append((h,right(Z,R.H0),1))
    h,U=join(out);out.clear()
    report('second projected',sum(map(len,U)))
    X={}
    for j,V in enumerate(U):
        for u,c in V.terms():
            e=list(h)
            for k,t in zip(axis,u):e[k]+=int(t)
            p=tuple(e)
            if p not in X:X[p]=Mat(cap,L.E.ncols())
            X[p][int(u[-1]),j]=c
    check(X)
    R.red.cache_clear();R.frac.cache_clear();R.ends.cache_clear()
    return X

