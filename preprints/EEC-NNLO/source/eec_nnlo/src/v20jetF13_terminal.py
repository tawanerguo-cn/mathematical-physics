"""Left contraction of last-axis endpoint recurrences before matrix products."""
from v20raypush import *
from copy import copy

def reduce_last(A,L,show=False):
    U=copy(L);U.E=zero(L.dim,1)
    cap=next(iter(A.values())).nrows()
    R=Reduction(U,cap-1)
    B=jump(1,cap)
    T={};Y={};ends={False:{},True:{}}
    for t,v in A.items():
        for i,n,(q,z) in R.split(t):
            assert not any(z)
            acc(T,(i,n),v*q)
    T={k:v for k,v in T.items()if not iszero(v)}
    def solve(y,m,W,first=True):
        G=((B*y)if first else y)*Q(1,m);X=G
        for k in range(cap-1):
            X=(B*X*W)*Q(-1,m)
            if iszero(X):break
            G=G+X
        return G
    if show:print('last partial',sorted(T),flush=True)
    while True:
        high=[(abs(n+1),n,i)for i,n in T if n!=-1]
        if not high:break
        _,n,i=max(high)
        m=n+1
        G=solve(T.pop((i,n)),m,L.right if n>=0 else L.M[i])
        if iszero(G):continue
        if i:
            assert n<-1
            c,z=power(R.delta[0,i],m)
            assert not any(z)
            acc(ends[False],(0,0),-G*c)
        else:acc(ends[n>=0],(abs(m),0),G*(1 if n>=0 else -1))
        for j,M in enumerate(L.M):
            if i==j or iszero(M):continue
            X=G*M
            if iszero(X):continue
            p=[0]*L.s;p[i]=m;p[j]=-1
            for a,t,(c,z)in R.frac(tuple(p)):
                if (a,t)==(i,n):
                    assert n>=0 and c==1
                    continue
                assert not any(z)
                acc(T,(a,t),-c*X)
    W=zero(cap,L.dim)
    for (i,n),v in T.items():W+=v*L.blocks[i]
    for right,tab in ends.items():
        lim=L.r1 if right else L.r0
        X=-L.right if right else L.left
        if not lim:
            if (0,0)in tab:W+=tab[0,0]*(L.H1 if right else L.H0)
            continue
        def F(k):
            return sum((power(R.delta[j,0],k if right else -k)[0]*L.M[j]
                        for j in range(1,L.s)),zero(L.n))
        target=zero(cap,L.n)
        while tab:
            d,r=max(tab,key=lambda u:(u[0],-u[1]))
            y=tab.pop((d,r))
            if r>=lim or iszero(y):continue
            if not d:
                for _ in range(r):y=B*y*X
                target+=y
                continue
            v=solve(y,d,-X,False)
            if r+1<lim:acc(tab,(d,r+1),-v)
            for k in range(1,d+1):acc(tab,(d-k,r),-B*v*F(k))
        W+=target*(L.H1 if right else L.H0)
    return W
