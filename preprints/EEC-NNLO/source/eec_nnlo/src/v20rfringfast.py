"""Sparse integer updates for the exceptional cycle-integral families."""
from v20rfringjob import *
import v20rftransfer as fast
from v20rthree_blocks import relation,lattice
from v20rhard_compact import shrink,shifts
from v20rfsplit import strong
from v20rayform import Reduction,mul,power
from v20rfpush import few,finish
from operator import itemgetter
from math import prod
import psutil
def mem():return int(psutil.Process().memory_info().rss//1048576)
def trim(A,keys,rel,d):
    for r in rel:
        if len(A)>100:A=lattice(A,r)
    return shrink(A,keys,min(d,4))if len(A)>150 else A

def reduce_limited(A,keys,rel,d,cap):
    if len(A)<=cap:return trim(A,keys,rel,d)
    # Keep lattice neighbours together. Distinct buckets may collide after
    # subsequent exact binomial reductions and are therefore added again.
    idx=[j for j in range(len(keys))if all(not u[j]and not v[j]for u,v,_,_ in rel)]
    idx.sort(key=lambda j:len(keys[j]))
    order=sorted(A,key=itemgetter(*idx))if idx else list(A)
    out={}
    for m in range(0,len(order),cap):
        chunk={k:A.pop(k)for k in order[m:m+cap]}
        B=trim(chunk,keys,rel,d)
        for k,v in B.items():
            if not v:continue
            if k in out:out[k]+=v
            else:out[k]=v
        del B,chunk
    return {k:v for k,v in out.items()if v}

def native(tab,L,N,nc,show=False,limit=1670000,fold=0,consume=False):
    start=monotonic()
    R=Reduction(L,N)
    @lru_cache(None)
    def split(d):
        g=R.one
        for k,v in zip(d,R.powers):
            if k:g=mul(g,power(v,k))
        z=tuple((i,n,*mul(g,v))for i,n,v in R.frac(d))
        for _,_,c,_ in z:fast.integer(c)
        return z
    cap=(N+1)*nc*L.n
    active=set(j for u,k in [*R.powers,*R.delta.values()]for j,v in enumerate(k)if v)
    fixed=tuple(i for i,j in R.hold if j not in active)
    axes=fixed+tuple(i for i,j in R.hold if j in active)+tuple(i for i in R.act if i is not None)
    keys=sorted(tab,key=itemgetter(*axes))if axes else list(tab)
    chunks=[];row={};cost=0
    subs=set()
    for k in keys:
        if not tab[k]:continue
        pa=split(tuple(k[i]if i is not None else 0 for i in R.act))
        w=cap*len(pa)
        subs.update((i,n)for i,n,c,q in pa)
        if row and cost+w>limit:
            chunks.append(row)
            row={};cost=0
        row[k]=tab[k];cost+=w
    if row:chunks.append(row)
    del keys,row
    plan=fast.instructions(R,N,subs)
    peak=0;out={};m=0
    rel=relation(R)
    folds=[]
    if fold>0:
        for j,ops in sorted(shifts(R.y.keys),reverse=True):
            (p,a),(q,b)=ops
            assert p==q==1 and a[j]==b[j]==-1
            if fold<2 and j not in active:continue
            folds.append(fast.seq([j,*a,*b]))
    folds.insert(0,str(len(folds)))
    if consume:tab.clear()
    for j,chunk in enumerate(chunks):
        A,p=fast.block(R,N,nc,chunk,split,folds,plan)
        if consume:chunk.clear()
        peak=max(peak,p);m+=len(A)
        if len(A)>150:
            for k in rel:A=lattice(A,k)
        for k,x in A.items():
            if k in out:out[k]+=x
            else:out[k]=x
        del A
        if show and len(chunks)>5 and (j%4==0 or j+1==len(chunks)):print('chunk',L.j,j+1,len(chunks),m,len(out),mem(),round(monotonic()-start,2),flush=True)
    out={k:v for k,v in out.items()if v}
    cap=max(1800,min(34000,840000//((N+1)*nc*L.E.ncols())))
    out=reduce_limited(out,R.y.keys,rel,len(L.order)-1,cap)
    if show:print('native',L.j,len(chunks),peak,m,len(out),mem(),round(monotonic()-start,2),flush=True)
    R.frac.cache_clear();R.ends.cache_clear();R.red.cache_clear();split.cache_clear()
    return out

def engine(D,E,order,face=None,show=True,limit=1800000,upto=3):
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
        z=len(order)-i
        L=Stage(D,order[i:])
        k=Set(D).lookup.get(L.x0)
        drop=k is None or all(u[k]>=0 for u in A)
        if show:print('stage',j,L.n,len(A),L.s,drop,mem(),round(monotonic()-st,2),flush=True)
        if i+1==len(order)and any(c!=1 for u in L.flags for k,c in u):
            signed=True
            L.E=eye(L.dim);L.out=zero(L.dim,1)
            L.outconn={f:None for f in D if not deg(f)[j]}
        else:D,C=L.advance(C,Z,drop)
        if z>=upto and len(A)>100 and not (z==3 and len(A)<10000 and L.n>=10):
            try:A=native(A,L,N,1,show,limit,int(z<=3)*2,True)
            except OverflowError:
                if not A:raise  # A consumed table cannot be used to retry a stage.
                A=strong(A,L,cap,1,show)
        else:A=strong(A,L,cap,1,show)
    if not signed:
        for k in A:
            for u,f in zip(k,Set(D).keys):
                if u:assert len(f)==1,(u,pp(f))
    h=sum(A.values(),zero(cap,L.dim if signed else C.nrows()))
    if not h:return {}
    V=finish(L,C,Z,h,show=show)if signed else coefficients(h,C,Z,N)
    return {str(j):str(q)for j,q in normalise(V,d).items()if q}
if __name__=='__main__':
    from v20rfseven_guard import install
    install(980)
    main(sys.argv[1:],engine=engine)
