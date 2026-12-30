"""Hard-loop 00 pentagon integration and checkpointing."""
from v20rfguard import guard
from v20r00 import *
from v20r00_pack import Pack
from v20r01pent import (rows,columns,terminal,resolved,mzv,cacheclear,status,front,strong,store,restore)
from v20input import save_lines
from pathlib import Path
import gzip,os
dest=results.parent/'build'/'v20rmv_00'
def cached(N,E,i):
    dest.mkdir(exist_ok=True,parents=True)
    f=dest/f'raw{i}.gz'
    if not f.exists():
        if i in (45,46,47,65,68):
            import v20kernel as ker
            from unittest.mock import patch
            from v20rfourzero import sources
            data=sources([g for g,*_ in groups()[N,E]])
            def streaming(self):
                for c in sorted(set(row[-1]for row in self.rows)):
                    yield from self.loop_terms(c)
            with patch.object(ker,'raw_loop',data.__getitem__),patch.object(ker.Family,'terms',streaming):
                T=raw(N,E,0,None,True)
            del data
        else:T=raw(N,E,0,None,True)
        from v20kernel import raw_loop
        raw_loop.cache_clear();gc.collect()
        q=f.with_suffix('.part')
        save_lines(q,([c,P,V,u,[str(y)for y in v.coeffs()]]for (c,P,V,u),v in T.items()))
        q.replace(f)
        return T
    D={}
    with gzip.open(f,'rt',encoding='utf8')as fp:
        for line in fp:
            c,P,V,u,f=json.loads(line)
            D[c,tuple(P),tuple(V),u]=Poly([Q(x)for x in f])
    return D

def push(D,A,order,verbose=True):
    from v20rfringnat import native
    from flint import ctx
    ctx.cap=16
    order=tuple(order);N=len(order)+1;nc=1
    start=time.monotonic();prof=[]
    K=mzv(N);C=K.base
    for i,j in enumerate(order):
        if not A:return {},prof
        if N:
            skip=min((q for q in range(N)if any(M[q,k]for M in A.values()for k in range(M.ncols()))),default=N)
            if skip:
                A={v:rows(y,range(skip,N+1))for v,y in A.items()}
                N-=skip;K=mzv(N);C=columns(C,range(K.r))
        if len(order)-i==4 and len(A)>2100 and os.environ.get('RMV_FOLD','0')=='1':
            from v20r01pent_horner import compress
            A=compress(A,D,order[i:],verbose)
            if not A:return {},prof
        if verbose:status('stage',j,C.nrows(),len(A),N,round(time.monotonic()-start,2))
        L=Stage(D,order[i:])
        if i+1==len(order):
            h=terminal(A,L);ans=resolved(L,C,K,h,show=verbose)
            break
        assert all(t==1 for a in L.flags for i0,t in a),L.flags
        q=Set(D).lookup.get(L.x0)
        drop=q is None or all(u[q]>=0 for u in A)
        D,C=L.advance(C,K,drop)
        if len(L.order)>=5:
            try:A=native(A,L,N,nc,verbose,limit=850000,fold=0)
            except OverflowError:A=front(A,L,N+1,nc,verbose,physical=(i>0))
        elif len(L.order)==4 and len(A)>2500 and os.environ.get('RMV_HORNER','0')=='1':
            from v20rmv_collect import strong as partial
            A=partial(A,L,N+1,nc,verbose)
        else:A=strong(A,L,N+1,nc,verbose)
        prof.append([j,L.n,L.s,len(A),C.nrows()])
    F=pref(N)
    out={j-N:s.expand(sum(ans[i]*F[j-i]for i in range(j+1)))for j in range(N+1)}
    return {j:str(v)for j,v in out.items()if v},prof

def process(i):
    N,E=list(groups())[i];ans=results/f'v20rmv_00_{i}_0.json'
    if ans.exists():return
    ids=[g for g,*_ in groups()[N,E]]
    T=cached(N,E,i)
    if i in range(65,70):
        from v20rmv_pinch import contracted
        return contracted(i,N,E,T,ans,ids)
    plan=best(N,E);cost,weights,piv,order=plan
    W=Pack(N,E,piv,len(order)+1)
    out=[];profile=[]
    for c in sorted(set(k[0]for k in T)):
        sub={k:v for k,v in T.items()if k[0]==c}
        A=W.packed(sub,0,True)
        for (col,n),Y in sorted(A.items()):
            f=dest/f'{i}_{col}_{n}.json'
            if not f.exists():
                v,p=push(W.D,Y,order,True)
                f.write_text(json.dumps([v,p])+'\n',encoding='utf8')
            v,p=json.loads(f.read_text(encoding='utf8'))
            out.extend([colors[col],n,0,int(h),z]for h,z in v.items())
            profile.append([col,n,p]);status('done',i,col,n)
        cacheclear();gc.collect()
    ans.write_text(json.dumps(dict(N=N,E=E,plan=plan,ids=ids,limit=0,terms=sorted(out),profiles=profile),indent=1)+'\n',encoding='utf8')
if __name__=='__main__':
    guard(870)
    for request in sys.argv[1:]:
        if request[0]=='r':
            for i in map(int,request[1:].split(',')):cached(*list(groups())[i],i)
        else:process(int(request))
