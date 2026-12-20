"""Polynomial coefficient transport with each root residue applied only once per pole."""
from v20rayform import Reduction,plus,power,Mat,Q
from v20raypush import jump
from collections import defaultdict


def acc1(T,x,M):
    if not M:
        return
    if x in T:
        T[x]+=M
    else:
        T[x]=M


def scale(M,c):
    if c==1:return M
    if c==-1:return -M
    return M*c


def fast(tab,L,report=False):
    cap=next(iter(tab.values())).nrows()
    R=Reduction(L,cap-1)
    b=jump(1,cap)
    tasks=defaultdict(dict)
    out={}
    for d,a in tab.items():
        if a:
            for i,n,(c,r) in R.split(d):
                acc1(tasks[i,n],r,scale(a,c))
    if report:print("split",sum(map(len,tasks.values())),flush=True)
    def compress(Y):
        if len(L.order)==2 and len(Y)>35:
            return canonical(Y,R.y.keys)
        return Y
    while True:
        work=[(i,n) for i,n in tasks if n!=-1]
        if not work:break
        i,n=max(work,key=lambda t:abs(t[1]+1))
        m=n+1
        ends={}
        if i:
            assert n<-1
            c,v=power(R.delta[0,i],m)
            acc1(ends,(v,0),R.H0*(-c))
        else:
            for (v,a),P in R.ends(n>=0,abs(m),0).items():
                if a<cap:
                    acc1(ends,(v,a),P if n>=0 else -P)
        terms=[]
        for j,F in enumerate(L.M):
            if i==j or not F:
                continue
            d=[0]*R.s
            d[i]=m
            d[j]=-1
            entries=[]
            for a,u,(c,r) in R.frac(tuple(d)):
                if (a,u)==(i,n):
                    assert m>0 and c==1 and not any(r)
                    continue
                assert abs(u+1)<abs(m)
                entries.append((a,u,-c,r))
            if entries:terms.append((F,entries))
        W=L.right if n>=0 else L.M[i]
        for v,y in compress(tasks.pop((i,n))).items():
            if not y:continue
            G=scale(b*y,Q(1,m))
            if not G:continue
            if W:
                z=G
                for h in range(cap-2):
                    z=b*z
                    if not z:break
                    z=scale(z*W,Q(-1,m))
                    if not z:break
                    G+=z
            for (v0,k),P in ends.items():
                if P:
                    acc1(out,plus(v,v0),(jump(k,cap)*G if k else G)*P)
            for F,entries in terms:
                A=G*F
                if not A:continue
                for a,u,c,r in entries:
                    acc1(tasks[a,u],plus(v,r),scale(A,c))
    for (i,n),group in tasks.items():
        assert n==-1
        for v,x in compress(group).items():
            if x:
                acc1(out,v,x*R.E[i])
    R.frac.cache_clear()
    R.ends.cache_clear()
    return {k:v for k,v in out.items() if v}


from v20rayform import Set, pp, ring
from functools import lru_cache
from itertools import combinations
from math import comb


def canonical(B,keys):
    """Horner expansion to the least common denominator on the penultimate axis.

    The remaining factors are homogeneous linear forms in the final variable
    and the gauge. This keeps the true output support linear in the degree.
    """
    ops=[]
    lookup={k:i for i,k in enumerate(keys)}
    for i,f in enumerate(keys):
        if len(f)==1:continue
        hold=[]
        for h,c in f:
            if sum(h)>1:return B
            if not sum(h):
                hold.append((None,c))
                continue
            j=lookup.get(((h,1),))
            if j is None:return B
            hold.append((j,c))
        ops.append((i,hold))
    for i,hold in ops:
        if not B:break
        U=defaultdict(dict)
        for k,M in B.items():
            if M:U[k[i]][k]=M
        if not U:return {}
        lo=min(U)
        for p in range(max(U),lo,-1):
            group=U[p-1]
            for k,M in U.pop(p).items():
                if not M:continue
                a=list(k)
                a[i]-=1
                for j,t in hold:
                    if j is not None:a[j]+=1
                    acc1(group,tuple(a),scale(M,t))
                    if j is not None:a[j]-=1
        C={k:t for k,t in U[lo].items()if t}
        if len(C)<=len(B)*1.25:B=C
    return B


@lru_cache(None)
def sums(keys):
    # Exact identities A=B+C among factors, including the projective unit.
    G=[pp(f) for f in keys]+[ring().constant(1)]
    d={str(h):i for i,h in enumerate(G)}
    out=[]
    for i,j in combinations(range(len(G)),2):
        k=d.get(str(G[i]+G[j]))
        if k is not None:
            out.append((k,i,j))
    return out


def combine_axis(B,triple):
    a,b,c=triple
    X=defaultdict(list)
    unit=len(next(iter(B)))
    for k,v in B.items():
        ka=k+(0,)
        f=[ka[a],ka[b],ka[c]]
        if unit in triple:
            f[triple.index(unit)]=-sum(f)
        m=list(ka)
        m[a]=m[b]=m[c]=0
        X[tuple(m),sum(f)].append((f,v))
    A={}
    for (m,h),group in X.items():
        d=len(group)
        if d==1:
            z,v=group[0]
            k=list(m)
            k[a],k[b],k[c]=z
            A[tuple(k[:-1])]=v
            continue
        lo=[min(row[i] for row,v in group)for i in range(3)]
        n=h-sum(lo)
        if n+1>=d:
            for z,v in group:
                k=list(m)
                k[a],k[b],k[c]=z
                A[tuple(k[:-1])]=v
            continue
        # Expand the least expensive coordinate of a=b+c.
        j=min(range(3),key=lambda i:sum(z[i]-lo[i] for z,v in group))
        r,s=((1,2),(0,2),(0,1))[j]
        Y={}
        for z,v in group:
            degree=z[j]-lo[j]
            for t in range(degree+1):
                coef=comb(degree,t)*(-1 if j and t%2 else 1)
                acc1(Y,z[s]-lo[s]+t,scale(v,coef))
        for t,w in Y.items():
            if w:
                k=list(m)
                k[a],k[b],k[c]=lo
                k[triple[r]]+=n-t
                k[triple[s]]+=t
                A[tuple(k[:-1])]=w
    return A


def compact2(B,D):
    if len(B)<100:return B
    rel=sums(Set(D).keys)
    for _ in range(3):
        n=len(B)
        for r in rel:
            if not B:break
            B=combine_axis(B,r)
        if len(B)>.9*n:break
    return B
