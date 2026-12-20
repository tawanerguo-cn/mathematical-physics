"""Batched ray integrations where an analytic primitive has already supplied a b."""
from v20rmv_hard import *
from v20rfringnat import native
from v20rmv_collect import strong as partial
from flint import ctx
def fixed(D,A,order,base=None,verbose=True,unjoined=False):
    if not A:return {},[]
    ctx.cap=16;ctx.threads=1
    order=tuple(order);N=next(iter(A.values())).nrows()-1
    start=time.monotonic();prof=[]
    K=mzv(N);C=K.base
    for i,j in enumerate(order):
        if not A:return {},prof
        if N:
            skip=min((q for q in range(N)if any(M[q,k]for M in A.values()for k in range(M.ncols()))),default=N)
            if skip:
                A={v:rows(y,range(skip,N+1))for v,y in A.items()}
                N-=skip;K=mzv(N);C=columns(C,range(K.r))
        if verbose:status('stage',j,C.nrows(),len(A),N,round(time.monotonic()-start,2))
        L=Stage(D,order[i:])
        if i+1==len(order):
            h=terminal(A,L)
            if unjoined:
                from v20jetdbl_general import contract,roots
                out=contract(L,C,K,h,show=verbose)
                rs=roots(L)
                assert all(x in (0,1,-1)for x in rs)
                return [[int(j-N),[(0,1,-1).index(rs[l])for l in w],int(z),str(v)]for (j,w,z),v in out.items()],prof
            ans=resolved(L,C,K,h,show=verbose)
            break
        assert all(t==1 for a in L.flags for i0,t in a),L.flags
        q=Set(D).lookup.get(L.x0)
        drop=q is None or all(u[q]>=0 for u in A)
        D,C=L.advance(C,K,drop)
        path=Path(base+f'_layer{i}.gz')if base and len(L.order)>=4 else None
        if path and path.exists():
            A=restore(path)
        elif len(L.order)>=5:
            try:A=native(A,L,N,1,verbose,limit=510000,fold=0)
            except OverflowError:A=front(A,L,N+1,1,verbose,physical=(i>0))
        elif len(L.order)==4 and len(A)>1400:
            A=partial(A,L,N+1,1,verbose)
        else:A=strong(A,L,N+1,1,verbose)
        if path and A and not path.exists():store(path,A)
        prof.append([j,L.n,L.s,len(A),C.nrows()])
        gc.collect()
    F=pref(N)
    out={j-N:s.expand(sum(ans[i]*F[j-i]for i in range(j+1)))for j in range(N+1)}
    return {j:str(v)for j,v in out.items()if v},prof

