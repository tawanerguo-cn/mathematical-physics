"""Forward integration with common-denominator reduction on every low-dimensional fibre."""
from v20rffin import *
from v20penraw import compact as few
from v20jseven_forward import gauge as gauge2
from v20rfsplit import strong as fast_mat
from time import monotonic
def gaugeplus(T,L):
    d=len(L.order)-1
    if d in (3,4) and len(T)>100:
        return few(T,L.outconn,L.order[1:])
    return gauge2(T,L)
def run(D,E,order,show=True,cutoff=370000,face=None,limit=4):
    ctx.cap=15
    d=len(order)+int(face is not None);N=d+1;cap=N+1
    Z=mzv(N);C=Z.base
    if face is None:A=vectors(E,N)
    else:
        C=join(Z.base,zero(1,Z.r))
        A={k:Mat([[p[i]if j==face else 0 for j in range(2)]for i in range(N+1)])for k,p in E.items()}
    signed=False
    st=monotonic()
    for i,j in enumerate(order):
        if not A:return {}
        if len(A)>160 and len(order)-i<=4:
            A=few(A,D,order[i:])
        if not A:return {}
        L=Stage(D,order[i:])
        k=Set(D).lookup.get(L.x0)
        drop=k is None or all(u[k]>=0 for u in A)
        if show:print('stage',j,L.n,len(A),L.s,drop,round(monotonic()-st,1),flush=True)
        if len(A)*C.nrows()>cutoff:raise ArithmeticError(('stage',i,j,len(A),C.nrows()))
        if i+1==len(order) and any(c!=1 for u in L.flags for k,c in u):
            signed=True
            L.E=eye(L.dim);L.out=zero(L.dim,1)
            L.outconn={f:None for f in D if not deg(f)[j]}
        else:D,C=L.advance(C,Z,drop)
        A=fast_mat(A,L,cap,1,show,limit)
    if not signed:
        for k in A:
            for u,f in zip(k,Set(D).keys):
                if u:assert len(f)==1,(u,pp(f))
    h=sum(A.values(),zero(cap,L.dim if signed else C.nrows()))
    if not h:return {}
    V=finish(L,C,Z,h,show=show)if signed else coefficients(h,C,Z,N)
    return {str(j):str(q)for j,q in normalise(V,d).items()if q}
def verified(D,E,order,show=False):
    if not E:return {}
    val=audit(D,E,list(order),False)
    bad=[x for x in val if x[1]==0 and x[2]<=0]
    assert not bad,bad
    return run(D,E,order,show)
