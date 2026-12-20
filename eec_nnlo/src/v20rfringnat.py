"""Sparse integer updates for the exceptional cycle-integral families."""
from v20rfringjob import *
import v20rthree_native as fast
from v20rthree_blocks import relation,lattice
from v20rhard_compact import shrink,shifts
from v20rfsplit import strong
from v20rayform import Reduction,mul,power
from v20rfpush import few,finish
from operator import itemgetter
from math import prod
import psutil
def mem():return int(psutil.Process().memory_info().rss//1048576)
def native(tab,L,N,nc,show=False,limit=1670000,fold=0):
    start=monotonic()
    R=Reduction(L,N)
    @lru_cache(None)
    def split(d):
        g=R.one
        for k,v in zip(d,R.powers):
            if k:g=mul(g,power(v,k))
        return tuple((i,n,*mul(g,v))for i,n,v in R.frac(d))
    cap=(N+1)*nc*L.n
    active=set(j for u,k in [*R.powers,*R.delta.values()]for j,v in enumerate(k)if v)
    fixed=tuple(i for i,j in R.hold if j not in active)
    axes=fixed+tuple(i for i,j in R.hold if j in active)+tuple(i for i in R.act if i is not None)
    keys=sorted(tab,key=itemgetter(*axes))if axes else list(tab)
    chunks=[];row={};cost=0
    for k in keys:
        if not tab[k]:continue
        w=cap*len(split(tuple(k[i]if i is not None else 0 for i in R.act)))
        if row and cost+w>limit:
            chunks.append(row)
            row={};cost=0
        row[k]=tab[k];cost+=w
    if row:chunks.append(row)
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
    for j,chunk in enumerate(chunks):
        A,p=fast.block(R,N,nc,chunk,split,folds)
        peak=max(peak,p);m+=len(A)
        if len(A)>150:
            for k in rel:A=lattice(A,k)
        for k,x in A.items():
            if k in out:out[k]+=x
            else:out[k]=x
        if show and len(chunks)>5 and (j%4==0 or j+1==len(chunks)):print('chunk',L.j,j+1,len(chunks),m,len(out),mem(),round(monotonic()-start,2),flush=True)
    out={k:v for k,v in out.items()if v}
    for r in rel:
        if len(out)>100:out=lattice(out,r)
    if len(out)>150:out=shrink(out,R.y.keys,min(len(L.order)-1,4))
    if show:print('native',L.j,len(chunks),peak,m,len(out),mem(),round(monotonic()-start,2),flush=True)
    R.frac.cache_clear();R.ends.cache_clear();R.red.cache_clear();split.cache_clear()
    return out

def engine(D,E,order,face=None,show=True,limit=3200000,upto=4):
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
        if z>=upto and len(A)>100:
            try:A=native(A,L,N,1,show,limit,0)
            except OverflowError:A=strong(A,L,cap,1,show)
        else:A=strong(A,L,cap,1,show)
    if not signed:
        for k in A:
            for u,f in zip(k,Set(D).keys):
                if u:assert len(f)==1,(u,pp(f))
    h=sum(A.values(),zero(cap,L.dim if signed else C.nrows()))
    if not h:return {}
    V=finish(L,C,Z,h,show=show)if signed else coefficients(h,C,Z,N)
    return {str(j):str(q)for j,q in normalise(V,d).items()if q}
if __name__=='__main__':main(sys.argv[1:],engine=engine)
