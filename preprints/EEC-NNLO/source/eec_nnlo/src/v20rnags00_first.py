"""Scalar projective-axis elimination with polynomial numerators in the remaining variables."""
from v20rnags00 import report
from v20rayform import Reduction,Mat,Q,fkey,ring,plus,power,mul
from flint import fmpq_mpoly_ctx as Ctx
from flint.utils.flint_exceptions import DomainError
from functools import lru_cache
from collections import defaultdict
from math import prod,comb

def expected(A,L,N,R,point):
    """Evaluate the independent matrix recurrence before assembling axes 2–5."""
    val=[sum(Q(q)*prod(point[j]**int(a)for j,a in enumerate(u)if a)for u,q in f)
         for f in R.y.keys]
    @lru_cache(None)
    def fac(i,a):return val[i]**a
    def power_at(u):return prod(fac(j,e)for j,e in enumerate(u)if e)
    V=defaultdict(lambda:Mat(N+1,L.n))
    for k,h in A.items():
        d=tuple(k[i]if i is not None else 0 for i in R.act)
        V[d]+=h*prod(fac(j,k[i])for i,j in R.hold if k[i])
    T=Mat(N+1,L.E.ncols())
    for d,Y in V.items():
        H=defaultdict(lambda:Mat(L.n,L.E.ncols()))
        scale=prod((q*power_at(u))**t for t,(q,u)in zip(d,R.powers)if t)
        for i,n,(q,u)in R.frac(d):
            c=scale*q*power_at(u)
            for (e,h),P in R.red(i,n).items():H[h]+=P*(c*power_at(e))
        for k,U in H.items():
            Z=Y*U
            for i in range(N+1-k):
                for j in range(U.ncols()):T[i+k,j]+=Z[i,j]
    count=len(V)
    def check(X):
        W=Mat(N+1,L.E.ncols())
        for k,h in X.items():W+=h*power_at(k)
        assert W==T,('first axis',W,T)
        report('first axis point matched',count,W.nrows()*W.ncols())
    return check

def first(A,L,N,consume=False):
    R=Reduction(L,N)
    assert L.s==3 and L.n==2 and not L.M[0]and L.r1==0
    W=[int(M[0,0])for M in L.M]
    assert sorted(W)==[-2,0,1]
    for M,w in zip(L.M,W):assert M==Mat([[w,0],[0,w]])
    assert R.H0==-R.E[1]*W[1]-R.E[2]*W[2]
    check=expected(A,L,N,R,tuple(Q(i+2,i+5)for i in range(12)))
    R.frac.cache_clear();R.red.cache_clear();R.ends.cache_clear()
    K=R.y
    J=L.order[1:]
    axis=[K.lookup[fkey(ring().gens()[k])]for k in J]
    oldaxis=[next(i for i,j in R.hold if j==k)for k in axis]
    C=Ctx.get(tuple('s'+str(i)for i in J)+('b','j'))
    b=C.gens()[-2];one=C.constant(1);zero=C.constant(0)
    cutoff=b**(N+1)
    def cast(f):
        T=defaultdict(int)
        for u,v in f:T[tuple(u[i]for i in J)+(0,0)]+=v
        return C.from_dict(dict(T))
    F=[cast(f)for f in K.keys]
    @lru_cache(24)
    def make(h):
        return prod((f**n for f,n in zip(F,h)if n),start=one)
    def diff(h,u):return tuple(a-c for a,c in zip(h,u))
    def cancel(h,P):
        if not P:return h,P
        m=list(h)
        for i,n in enumerate(m):
            if n>=0 or i in axis:continue
            while m[i]<0:
                try:P=P/F[i]
                except DomainError:break
                m[i]+=1
        return tuple(m),P
    def lift(T,u):
        if not T:return T
        v=tuple(x if i in axis else 0 for i,x in enumerate(u))
        if any(v):T*=make(v)
        for i,w in enumerate(u):
            if not w or i in axis:continue
            for _ in range(w):T*=F[i]
        return T
    def horner(A,lo):
        if len(A)==1:
            h,y,q=A[0]
            return lift(y*q,diff(h,lo))
        h=tuple(map(min,zip(*(v for v,y,q in A))))
        counts=[sum(p[i]!=k for p,y,q in A)for i,k in enumerate(h)]
        if max(counts)==0:
            V=sum((y*q for p,y,q in A),zero)
        else:
            j=max(range(K.n),key=lambda i:(counts[i],len(F[i])))
            B=[];C0=[]
            for t in A:(C0 if t[0][j]==h[j]else B).append(t)
            V=horner(B,h)+horner(C0,h)
        return lift(V,diff(h,lo))
    def combine(parts):
        if not parts:return K.one[1],zero
        h=tuple(map(min,zip(*(p for p,t,r in parts))))
        return cancel(h,horner(parts,h))
    def encode(d,items):
        lo=tuple(map(min,zip(*items)))
        cuts=defaultdict(dict)
        for k,V in items.items():
            p=[0]*K.n
            for i,j in R.hold:
                if j not in axis:p[j]=k[i]-lo[i]
            e=tuple(k[i]-lo[i]for i in oldaxis)
            D=cuts[tuple(p)]
            for q,x in enumerate(V.entries()):
                if x:D[e+divmod(q,2)]=x
        scale=[0]*K.n
        for i,j in R.hold:scale[j]=lo[i]
        pieces=[]
        while cuts:
            k,X=cuts.popitem()
            if X:pieces.append((k,C.from_dict(X),1))
        U=horner(pieces,K.one[1])if pieces else zero
        return cancel(tuple(scale),U)
    groups=defaultdict(dict)
    for k,V in A.items():
        if V:groups[tuple(k[i]if i is not None else 0 for i in R.act)][k]=V
    report('first blocks',len(groups),len(A))
    if consume:A.clear()
    pending=defaultdict(list)
    for idx,(d,items)in enumerate(groups.items()):
        assert d[0]>=0 and sum(d)<0,d
        scale=K.one
        for a,u in zip(d,R.powers):
            if a:scale=mul(scale,power(u,a))
        h,U=encode(d,items)
        if not U:continue
        # Local Taylor expansion keeps all differences as unexpanded factors.
        # d[0]>=0, sum(d)<0 guarantees no origin pole or polynomial part.
        for i in (1,2):
            if d[i]>=0:continue
            j=3-i
            for p in range(min(d[0]+1,-d[i])):
                base=mul(scale,power(R.delta[i,0],d[0]-p))
                for r in range(-d[i]-p):
                    if d[j]>=0 and d[j]<r:break
                    w=comb(d[0],p)*(comb(d[j],r)if d[j]>=0 else (-1)**r*comb(r-d[j]-1,r))
                    q,e=mul(base,power(R.delta[i,j],d[j]-r))
                    pending[i,d[i]+p+r].append((plus(h,e),U,w*q))
        if idx%25==0:report('encoded',idx,len(groups),len(U),len(pending))
    del groups,items
    roots={}
    while pending:
        i,n=min(pending,key=lambda t:t[1])
        report('reduce',i,n,len(pending[i,n]))
        h,V=combine(pending.pop((i,n)))
        if not V:continue
        report('pole',i,n,len(V))
        if n==-1:
            roots[i]=(h,V)
            continue
        m=n+1
        s=sum((Q((-W[i])**j,m**(j+1))*b**(1+j) for j in range(N)),zero)
        G=(V*s)%cutoff
        if not G:continue
        q,e=power(R.delta[0,i],m)
        for a in (1,2):
            pending[a,-1].append((plus(h,e),G,q*W[a]))
        j=3-i
        d=[0]*3;d[i]=m;d[j]=-1
        for a,l,(q,e)in R.frac(tuple(d)):
            assert a and l>n and l<0
            pending[a,l].append((plus(h,e),G,-W[j]*q))
    out=roots
    if not out:
        check({})
        return {}
    base=tuple(map(min,zip(*(p for p,v in out.values()))))
    coeff={(i,j):[(k,R.E[i][j,k])for k in range(L.E.ncols())if R.E[i][j,k]]for i in (1,2)for j in range(2)}
    X={}
    for i,(u,V)in out.items():
        G=lift(V,diff(u,base))
        report('initial output',i,len(G))
        for idx in range(len(G)):
            p=G.monomial(idx);q=G.coefficient(idx)
            k=list(base)
            for r,t in zip(axis,p):k[r]+=int(t)
            k=tuple(k)
            if k not in X:X[k]=Mat(N+1,L.E.ncols())
            for b0,w in coeff[i,int(p[-1])]:X[k][int(p[-2]),b0]+=w*q
    make.cache_clear()
    check(X)
    R.frac.cache_clear();R.red.cache_clear();R.ends.cache_clear()
    return {k:v for k,v in X.items()if v}

