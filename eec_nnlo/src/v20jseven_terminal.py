"""Terminal simplification in the single remaining homogeneous gauge.

The usual endpoint recurrence propagates n by (s*n) matrices. Here the
incoming polynomial rows have already been contracted on the left, so
only (N+1) by n matrices are propagated. Every leftover gauge monomial
is unity.
"""
from collections import defaultdict
from v20rayform import Reduction,power,zero,join,Q,deg,pp
from v20raypush import jump

def tail(A,L,report=False):
    assert len(L.order)==1
    cap=next(iter(A.values())).nrows()
    b=jump(1,cap)
    # The reduction object only supplies scalar partial-fraction identities.
    L.E=zero(L.dim,1);L.out=zero(L.dim,1)
    L.outconn={f:None for f in L.D if not deg(f)[L.j]}
    assert all(len(k)==1 for k in L.outconn)
    R=Reduction(L,cap-1)
    nil=lambda:zero(cap,L.n)
    T=defaultdict(nil)
    for v,t in A.items():
        for i,n,(c,p)in R.split(v):T[i,n]+=t*c
    if report:print('terminal',L.n,L.s,L.r0,L.r1,len(T),flush=True)
    V=[nil()for j in range(L.s)]
    boundary=[nil(),nil()]
    W=defaultdict(nil)
    def solve(t,m,M):
        # Right multiply by (m+bM)^-1 in the series ring.
        z=t*Q(1,m);g=z
        for j in range(1,cap):
            z=b*z
            if not z:break
            z=z*M*Q(-1,m)
            if not z:break
            g=g+z
        return g
    while T:
        i,n=max(T,key=lambda q:abs(q[1]+1))
        y=T.pop((i,n))
        if not y:continue
        if n==-1:
            V[i]+=y
            continue
        m=n+1
        g=solve(b*y,m,L.right if n>=0 else L.M[i])
        if not g:continue
        if i:
            assert n<-1
            c,_=power(R.delta[0,i],m)
            boundary[0]-=g*c
        elif n<0:W[0,-m,0]-=g
        else:W[1,m,0]+=g
        for j,M in enumerate(L.M):
            if i==j or not M:continue
            z=g*M
            if not z:continue
            d=[0]*L.s;d[i]=m;d[j]=-1
            for a,u,(c,p)in R.frac(tuple(d)):
                if (a,u)==(i,n):
                    assert n>=0 and c==1 and not any(p)
                    continue
                assert abs(u+1)<abs(m)
                T[a,u]-=z*c
    while W:
        e,d,r=max(W,key=lambda a:(a[1],-a[2]))
        y=W.pop((e,d,r))
        if not y or r>=(L.r1 if e else L.r0)or r>=cap:continue
        X=-L.right if e else L.left
        if not d:
            for _ in range(r):y=b*y*X
            boundary[e]+=y
            continue
        g=solve(y,d,-X)
        W[e,d,r+1]-=g
        for j in range(1,L.s):
            z=(b*g)*L.M[j]
            if not z:continue
            for k in range(1,d+1):
                c,_=power(R.delta[j,0],k if e else -k)
                W[e,d-k,r]-=z*c
    for j in range(L.s):V[j]-=boundary[0]*L.M[j]
    if L.r1:V.append(boundary[0]+boundary[1])
    R.frac.cache_clear()
    return join(*(y.transpose()for y in V)).transpose()

def validate():
    from v20rayform import Stage,Set,ring,fkey,eye,Mat
    from v20raypush import forward
    x,y=ring().gens()[:2];z=zero(2)
    n=Mat([[0,1],[0,0]]);q=Mat([[2,3],[4,1]])
    for M,H in [(n,n.transpose()),(q,z),(z,q),(q,n),(z,z)]:
        D={fkey(x):M,fkey(x+y):q,fkey(x+2*y):H-M-q,fkey(y):-H}
        L=Stage(D,(0,));K=Set(D)
        A={}
        for i,(a,c,t) in enumerate([(-4,0,0),(0,-3,1),(1,-1,-1),(3,0,0),(0,-1,0),(-1,-1,-3),(0,1,1)]):
            g,p=K.product([(x,a),(x+y,c),(x+2*y,t),(y,-1-a-c-t)])
            A[p]=Mat([[1+i+j,2-i*j]for j in range(9)])*g
        w=tail(A,L)
        L.E=eye(L.dim)
        v=sum(forward(A,L).values(),zero(9,L.dim))
        assert w==v,(M,H,w-v)
    return True
if __name__=='__main__':print(validate())
