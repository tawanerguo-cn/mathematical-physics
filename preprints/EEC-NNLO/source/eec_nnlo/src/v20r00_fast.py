"""Use the native integer projector for early rays and a common denominator
for the low-dimensional tail. One (color, power) per job."""
from v20rmv_hard import Mat,Set,Stage,mzv,columns,rows,terminal,resolved,pref,status,cacheclear,s,time,strong,front
from v20r01pent_horner import compress
from v20rfringnat import native
from flint import ctx
from v20input import results
from v20r01pent import store,restore
import gc,os

def by_column(A,D,rem,L,K,show=False):
    """Decompose the transverse row in the incoming logarithmic basis.
    Every entry uses the same projected basis and endpoint prescription."""
    W={}
    for j in range(L.n):
        T={}
        for k,M in A.items():
            q=columns(M,[j])
            if q:T[k]=q
        if not T:continue
        if show:status('column',j,len(T))
        B=compress(T,D,rem,show)
        del T
        if not B:continue
        for k,v in B.items():
            M=Mat(K+1,L.n)
            for t,q in enumerate(v.entries()):M[t,j]=q
            B[k]=M
        U=strong(B,L,K+1,1,show)
        del B
        for k,M in U.items():
            if k in W:W[k]+=M
            else:W[k]=M
        del U
        gc.collect()
    return {k:v for k,v in W.items()if v}

def push(D,A,path,show=False,tag=None,extra=0,matched=False):
    ctx.cap=max(16,ctx.cap)
    K=len(path)+1+extra;Z=mzv(K);C=Z.base
    profile=[]
    start=time.monotonic()
    for i,j in enumerate(path):
        if not A:return {},profile
        skip=next((q for q in range(K)if any(M[q,k]for M in A.values()for k in range(M.ncols()))),K)
        if skip:
            A={v:rows(y,range(skip,K+1))for v,y in A.items()}
            K-=skip;Z=mzv(K);C=columns(C,range(Z.r))
        if show:status('stage',j,C.nrows(),len(A),K,round(time.monotonic()-start,2))
        rem=path[i:]
        local=(len(rem)==4 and os.getenv('R00_LOCAL','0')=='1')
        split=not local and (len(rem)==4 and len(A)>18000 and C.nrows()>=3)
        if len(rem)in (3,4) and len(A)>400 and not split and not local:
            A=compress(A,D,rem,show)
            if not A:return {},profile
        L=Stage(D,rem)
        if len(rem)==1:
            h=terminal(A,L)
            if matched:
                from v20last import close
                ans=close(L,C,Z,h,show=show)
            else:ans=resolved(L,C,Z,h,show=show)
            break
        assert all(t==1 for v in L.flags for k,t in v)
        k=Set(D).lookup.get(L.x0)
        drop=k is None or all(u[k]>=0 for u in A)
        prev=D
        D,C=L.advance(C,Z,drop)
        cache=None
        if len(rem)>=4 and tag and len(A)>1500:
            folder=results.parent/'build'/'v20r00'
            folder.mkdir(exist_ok=True)
            cache=folder/f'{tag}_{i}_{K}_{L.n}_{C.nrows()}_{int(drop)}.gz'
        if cache and cache.is_file():
            A=restore(cache)
        elif local:
            from v20rmv_collect import strong as collect
            A=collect(A,L,K+1,1,show)
        elif split:A=by_column(A,prev,rem,L,K,show)
        elif len(rem)>=5:
            try:A=native(A,L,K,1,show,limit=800000,fold=0)
            except OverflowError:A=front(A,L,K+1,1,show,physical=(i>0))
        else:A=strong(A,L,K+1,1,show)
        if cache and not cache.exists():store(cache,A)
        profile.append([j,L.n,L.s,len(A),C.nrows()])
    F=pref(K)
    out={j-K:s.expand(sum(ans[i]*F[j-i]for i in range(j+1)))for j in range(K+1)}
    return {j:str(v)for j,v in out.items()if v},profile
