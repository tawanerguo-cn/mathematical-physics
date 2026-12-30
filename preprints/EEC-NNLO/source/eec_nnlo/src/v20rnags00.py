"""Bare 00 groups 70,71. Single-column propagation with per-axis checkpoints."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(930)
from v20rfseven_guard import usage,memory
from v20rmv_hard import (Pack,groups,best,cached,dest,results,colors,rows,columns,mzv,
     terminal,resolved,cacheclear,front,strong,store,restore,Stage,Set,pref,s)
from v20rfringnat import native
from flint import ctx
import json,gc,os,time
work=results.parent/'build'/'v20rnags00'
work.mkdir(exist_ok=True,parents=True)
tic=time.monotonic()
def report(*args):
    print(*args,'rss,private',tuple(map(int,usage())),'s',round(time.monotonic()-tic,1),flush=True)
def atomic(f,obj):
    tmp=f.with_suffix('.part')
    tmp.write_text(json.dumps(obj,indent=1)+'\n',encoding='utf8')
    os.replace(tmp,f)
def advance(A,L,N,k,impl='front',verbose=True):
    size=len(L.order)
    if k==0 and impl=='scalar':
        from v20rnags00_first import first
        return first(A,L,N,consume=True)
    if size>=6:
        try:return native(A,L,N,1,verbose,limit=690000,fold=0)
        except OverflowError:return front(A,L,N+1,1,verbose,physical=k>0)
    if size==5 and impl=='front':
        return front(A,L,N+1,1,verbose,physical=True)
    if 3<=size<=5 and len(A)>600:
        from v20rnags00_split import strong_fast
        return strong_fast(A,L,N+1,1,verbose,high=impl=='scalar' and k==1)
    return strong(A,L,N+1,1,verbose,limit=5)

def push(D,A,order,tag,impl='front',cache=True,extra=0,stop_after=None):
    ctx.cap=16
    order=tuple(order);N=len(order)+1+extra
    K=mzv(N);C=K.base
    if extra:
        from v20stage import join
        assert extra==1
        C=join(C,C)
    profile=[]
    for i,j in enumerate(order):
        if not A:return {},profile
        original=A if i==0 and impl=='scalar'else None
        if N:
            skip=min((q for q in range(N)if any(M[q,k]for M in A.values()for k in range(M.ncols()))),default=N)
            if skip:
                A={v:rows(y,range(skip,N+1))for v,y in A.items()}
                N-=skip;K=mzv(N);C=columns(C,range(K.r))
                if original is not None:original.clear()
        report('stage',i,j,'rank',C.nrows(),'active',len(A),'N',N)
        L=Stage(D,order[i:])
        if i+1==len(order):
            h=terminal(A,L)
            ans=resolved(L,C,K,h,show=True)
            break
        assert all(t==1 for a in L.flags for i0,t in a),L.flags
        q=Set(D).lookup.get(L.x0)
        drop=q is None or all(u[q]>=0 for u in A)
        D,C=L.advance(C,K,drop)
        filename=work/f'{tag}_{i}.gz'
        if cache and filename.exists():
            A=restore(filename)
            report('restored',i,j,len(A))
        else:
            A=advance(A,L,N,i,impl)
            report('advanced',i,j,len(A))
            if cache and A and i<=4:store(filename,A)
        profile.append([j,L.n,L.s,len(A),C.nrows()])
        if original is not None:original.clear()
        if stop_after==i+1:
            assert cache and filename.exists()
            return None,profile
    F=pref(N)
    out={j-N:s.expand(sum(ans[i]*F[j-i]for i in range(j+1)))for j in range(N+1)}
    return {j:str(v)for j,v in out.items()if v},profile


def process(i,cols=None,limit=0):
    assert i in (70,71)
    N,E=list(groups())[i]
    T=cached(N,E,i)
    wanted=set((c,n) for c,P,V,u in T for n in range(P[0],limit+1))
    del T
    gc.collect()
    if i==71:
        from v20rnags00_faces import reduce_one
        from v20rnags00_fused import compose
        for c,n in sorted(wanted):
            if cols and c not in cols:continue
            assert n==0
            faces=tuple(j for j in (2,3)if not (work/f'v20rnags00_71_{c}_0_p1f{j}a0.json').exists())
            if faces:reduce_one(71,c,0,1,faces)
        if not cols and limit==0:compose(71)
    else:
        from v20rnags00_tiles import run
        from v20rnags00_beta import beta_sum
        for c,n in sorted(wanted,key=lambda k:(k[1],k[0])):
            if cols and c not in cols:continue
            if c==2 and n==0:
                from v20rnags00_high import run_high
                run_high()
            elif n==0:
                from v20rnags00_beta import beta_run
                beta_run(c,n)
            else:run(c,n)
        if not cols and limit in (-1,0):beta_sum(limit)
if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('group',type=int,nargs='+',choices=(70,71))
    parser.add_argument('--cols',type=int,nargs='+')
    parser.add_argument('--limit',type=int,default=0,choices=(-2,-1,0))
    args=parser.parse_args()
    for i in args.group:process(i,args.cols,args.limit)
