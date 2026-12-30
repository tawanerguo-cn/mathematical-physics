"""Forward pole recurrence adapted from v20jetdbl_fast for arbitrary precision."""
from v20rayform import *
@lru_cache(None)
def jump(m,cap):return Mat([[int(i==j+m)for j in range(cap)]for i in range(cap)])
def forward(tab,L,report=False):
    cap=next(iter(tab.values())).nrows()
    def shift(m):return jump(m,cap)
    R=Reduction(L,cap-1)
    # Resolve the farthest poles first, including the polynomial at infinity.
    tasks=defaultdict(dict)
    out={}
    def push(i,n,v,y):
        acc(tasks[i,n],v,y)
    for d,a in tab.items():
        for i,n,(c,r) in R.split(d):push(i,n,r,a*c)
    if report:print('partial',sum(map(len,tasks.values())),flush=True)
    while True:
        orders=[(n,i)for i,n in tasks if n!=-1]
        if not orders:break
        n,i=max(orders,key=lambda k:abs(k[0]+1))
        m=n+1
        ends={}
        if i:
            assert n<-1
            c,v=power(R.delta[0,i],m)
            acc(ends,(v,0),R.H0*(-c))
        elif n<0:
            for (v,a),P in R.ends(False,-m,0).items():acc(ends,(v,a),-P)
        else:
            for (v,a),P in R.ends(True,m,0).items():acc(ends,(v,a),P)
        mons={}
        for j in range(R.s):
            if i==j or iszero(L.M[j]):continue
            d=[0]*R.s;d[i]=m;d[j]-=1
            for a,u,(c,r)in R.frac(tuple(d)):
                if (a,u)==(i,n):
                    assert m>0 and c==1 and not any(r)
                    continue
                assert abs(u+1)<abs(m)
                acc(mons,(a,u,r),-c*L.M[j])
        W=L.right if n>=0 else L.M[i]
        decay=Q(-1,m)
        for v,y in tasks.pop((i,n)).items():
            # G=b*Y*(m+b*W)^-1
            G=(shift(1)*y)*Q(1,m)
            if iszero(G):continue
            nx=G
            for _ in range(cap-2):
                nx=(shift(1)*nx*W)*decay
                if iszero(nx):break
                G=G+nx
            for (v0,k),P in ends.items():
                if k<cap and not iszero(P):acc(out,plus(v,v0),shift(k)*G*P)
            for (a,u,r),D in mons.items():push(a,u,plus(v,r),G*D)
    for (i,n),group in tasks.items():
        assert n==-1
        for v,x in group.items():
            acc(out,v,x*R.E[i])
    R.frac.cache_clear();R.ends.cache_clear();R.red.cache_clear()
    return {v:y for v,y in out.items()if not iszero(y)}
