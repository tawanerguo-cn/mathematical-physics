"""Memory-bounded push for the higher-degree Gaussian branches.
The penultimate split uses the same polynomial Taylor denominator as earlier layers.
"""
from v20rfeuler_run import *
from v20rfeuler_alt import change
from v20rfpush import (Stage,Set,eye,deg,mzv,vectors,normalise,zero,coefficients,finish,few)
from v20rfsplit import strong,packsplit,Mat
from v20input import ROOT
from types import FunctionType
import gzip
import psutil
from hashlib import sha256
work=ROOT/'build'/'v20rfeuler'
def bounded(f):
    # Private function namespace. No imported module is modified.
    g=dict(f.__globals__,split=packsplit)
    return FunctionType(f.__code__,g,f.__name__,f.__defaults__,f.__closure__)
left=bounded(strong)

def matlist(C):
    return [C.nrows(),C.ncols(),[[i,j,str(v)]for i,row in enumerate(C.tolist())for j,v in enumerate(row)if v]]
def unmat(C):
    a,b,t=C;U=Mat(a,b)
    for i,j,v in t:U[i,j]=Q(v)
    return U
def save_stage(path,D,C,A):
    work.mkdir(exist_ok=True)
    t=path.with_suffix('.new')
    with gzip.open(t,'wt',encoding='utf8',compresslevel=2)as f:
        f.write(json.dumps([[[k,matlist(v)]for k,v in D.items()],matlist(C)])+'\n')
        for k,v in A.items():f.write(json.dumps([k,matlist(v)])+'\n')
    t.replace(path)
def read_stage(path):
    with gzip.open(path,'rt',encoding='utf8')as f:
        d,c=json.loads(next(f));D={tuple((tuple(h),a)for h,a in k):unmat(v)for k,v in d}
        return D,unmat(c),{tuple(k):unmat(v) for k,v in map(json.loads,f)}

def push2(uid,D,E,order,show=True):
    d=len(order);N=d+1;cap=N+1;Z=mzv(N);C=Z.base
    signature=sha256(str((uid,order,sorted((k,str(v))for k,v in E.items()))).encode()).hexdigest()[:12]
    path=work/f'v20rfeuler_{uid}_{signature}.jsonl.gz'
    start=0
    if path.exists():
        D,C,A=read_stage(path);start=d-2
    else:A=vectors(E,N)
    proc=psutil.Process();signed=False;tic=time.monotonic()
    for i,j in enumerate(order):
        if i<start:continue
        if not A:return {}
        if len(A)>160 and d-i<=4:
            A=few(A,D,order[i:])
        if not A:return {}
        if d-i==2 and start==0:save_stage(path,D,C,A)
        L=Stage(D,order[i:])
        k=Set(D).lookup.get(L.x0)
        drop=k is None or all(u[k]>=0 for u in A)
        if show:print('axis',uid,j,L.n,len(A),L.s,drop,round(time.monotonic()-tic,2),int(proc.memory_info().rss/2**20),flush=True)
        if i+1==d and any(c!=1 for u in L.flags for k,c in u):
            signed=True
            L.E=eye(L.dim);L.out=zero(L.dim,1)
            L.outconn={f:None for f in D if not deg(f)[j]}
        else:D,C=L.advance(C,Z,drop)
        A=left(A,L,cap,1,show,6)
        gc.collect()
    if not signed:
        for k in A:
            assert all(not u or len(f)==1 for u,f in zip(k,Set(D).keys))
    h=sum(A.values(),zero(cap,L.dim if signed else C.nrows()))
    if not h:return {}
    V=finish(L,C,Z,h,show=show)if signed else coefficients(h,C,Z,N)
    return {str(j):str(q)for j,q in normalise(V,d).items()if q and j<=0}
def run2(only=(),show=True):
    K=checkpoint();B=bank();tic=time.monotonic()
    for i,e in ((164,3),(172,0),(172,3),(164,0),(200,0),(200,3)):
        for c,(k,t)in sorted(B[i,e].items(),key=lambda item:len(item[1][1])):
            uid=f'{i}_{e}_{c}'
            if only and not any(uid.startswith(a)for a in only):continue
            if uid in K['rows']:continue
            D,E,o=unit(i,k,t)
            if i==172:D,E,o=change(i,e,D,E,o)
            rays=audit(D,E,list(o),False)
            assert not [r for r in rays if r[1]==0 and r[2]<=0]
            count=len(E)
            E=compact2(E,D)
            V=push2(uid,D,E,o,show)
            K['rows'][uid]=dict(idx=i,c=c,edge=e,I=k[0],p=k[1],J=k[2],rays=len(rays),initial=count,
                packed=len(E),order=o,combined_t_w=bool(i!=200 and e==3),b=V,implementation='packed')
            summary(K,B)
            print('finished',uid,round(time.monotonic()-tic,2),V.get('-3'),flush=True)
            del D,E
            gc.collect()
    summary(K,B)
if __name__=='__main__':
    guard(900)
    run2(tuple(sys.argv[1:]))

