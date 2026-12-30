"""Regular RV 11 pentagons. Reuse the positive-ray chart and evaluate
separately checked work units with vector-valued rational reduction."""
from v20rfguard import guard
import os
if __name__=='__main__':guard(min(960,int(os.environ.get('PENT_LIMIT','960'))))
import v20rmv_eval as original
from v20rmv_eval import (planned,inventory,records,ctx,quotient,fmpq_poly,defaultdict,
    zero,monotonic,mzv,status,rows,columns,Stage,Set,terminal,resolved,pref0,
    sy,results,json,gc,cacheclear,audit)
from v20rfsplit import strong
from v20r01pent_fast import front
import gzip
from flint import fmpq as Q,fmpq_mat as Mat
from v20input import save_lines

def advance(L,C,K,drop):
    # In a penultimate fibre the transported space frequently has full rank.
    # The logarithmic connection and its boundary already give an exact
    # (possibly redundant) representation; no expensive row-span search is
    # needed before the last integral on this path.
    if len(L.order)!=2 or L.n<100 or os.environ.get('PENT_SPAN')=='1':
        return L.advance(C,K,drop)
    from v20ray import join,eye
    D=L.connection()
    V=L.boundary(C,K)
    E=eye(L.dim)
    if drop:
        keep=range(L.n,L.dim)
        V=rows(V,keep)
        for k,H in D.items():
            H=rows(H,keep)
            assert not columns(H,range(L.n))
            D[k]=columns(H,keep)
        E=join(zero(L.n,V.nrows()),eye(V.nrows()))
    L.E=E;L.out=V;L.outconn=D
    return D,V

def store(p,A):
    if not A:return
    a=next(iter(A.values()))
    def lines():
        yield [a.nrows(),a.ncols()]
        for k,v in A.items():yield [k,[(i,str(a))for i,a in enumerate(v.entries())if a]]
    tmp=p.with_suffix('.part')
    save_lines(tmp,lines());tmp.replace(p)

def restore(p):
    A={}
    with gzip.open(p,'rt',encoding='utf8')as fp:
        nr,nc=json.loads(next(fp))
        for line in fp:
            k,v=json.loads(line)
            z=Mat(nr,nc)
            for i,x in v:z[i//nc,i%nc]=Q(x)
            A[tuple(k)]=z
    return A

def push(D,V,order,verbose=True,tag=None):
    ctx.cap=16
    order=tuple(order);N=len(order)+1
    S={c:{k:fmpq_poly([q[j]for j in range(N+1)])for k,q in T.items()if q}for c,T in V.items()}
    S,combos=quotient(S)
    nc=len(S);ids=tuple(S)
    A=defaultdict(lambda:zero(nc*(N+1),1))
    for j,c in enumerate(S):
        for k,p in S[c].items():
            for i,v in enumerate(p.coeffs()):
                if v:A[k][i*nc+j,0]=v
    A=dict(A);start=monotonic();prof=[]
    K=mzv(min(N,8));C=K.base
    if verbose:status('start',order,N,nc,len(A))
    for i,j in enumerate(order):
        if not A:break
        if i and N:
            skip=0
            for p in range(N):
                if any(M[a,k]for M in A.values()for a in range(nc*p,nc*(p+1))for k in range(M.ncols())):break
                skip+=1
            if skip:
                A={v:rows(y,range(nc*skip,(N+1)*nc))for v,y in A.items()}
                N-=skip;K=mzv(min(N,8));C=columns(C,range(K.r))
        path=results/f'v20r01pent_{tag}_after{i}.gz'
        save=tag is not None and len(order)-i>=3
        late=5 if len(order)==7 else 4
        if 4<=len(order)-i<=late and len(A)>2600 and os.environ.get('PENT_FOLD','1')=='1':
            from v20r01pent_horner import compress
            A=compress(A,D,order[i:],verbose)
            if not A:break
        if verbose:status('stage',j,C.nrows(),len(A),N,round(monotonic()-start,2))
        if i+1==len(order):
            from v20r01pent_terminal import make_terminal
            L=make_terminal(D,j)
            ans={}
            for p,c in enumerate(ids):
                H={v:rows(y,range(p,y.nrows(),nc))for v,y in A.items()}
                h=terminal(H,L)
                ans[c]=resolved(L,C,K,h,show=verbose)
            break
        L=Stage(D,order[i:])
        assert all(t==1 for a in L.flags for i0,t in a),L.flags
        q=Set(D).lookup.get(L.x0)
        drop=q is None or all(u[q]>=0 for u in A)
        D,C=advance(L,C,K,drop)
        # The first high-dimensional fibres have low rank, but expanding
        # every denominator separately here costs hundreds of MiB.
        if verbose:status('rank',j,C.nrows(),round(monotonic()-start,2))
        if save and path.is_file():
            A=restore(path)
            status('resume',i,len(A))
        elif len(L.order)>late and os.environ.get('PENT_IMPL','native')=='native':
            from v20rfringnat import native
            try:A=native(A,L,N,nc,verbose,limit=1_000_000,fold=0)
            except OverflowError:
                A=front(A,L,N+1,nc,verbose,physical=(i>0))
        elif len(L.order)>late or (os.environ.get('PENT_IMPL')=='front' and len(L.order)==4):
            A=front(A,L,N+1,nc,verbose,physical=(i>0))
        else:A=strong(A,L,N+1,nc,verbose,limit=late)
        if save and not path.is_file():store(path,A)
        prof.append([j,L.n,L.s,len(A),C.nrows()])
    if not A:return {c:{}for c in combos},prof
    F=pref0(N)
    out={}
    for color,S0 in combos.items():
        q=[sum((sy.Rational(str(v))*ans[u][i]for u,v in S0.items()),sy.S.Zero)for i in range(N+1)]
        out[color]={j-N:sy.expand(sum(q[i]*F[j-i]for i in range(j+1)))for j in range(N+1)}
    return out,prof

def work(i,cols):
    start=monotonic();row=inventory()[i]
    plan,order=planned(row)
    V=plan.make(records(row,cols))
    E={k:v for T in V.values()for k,v in T.items()}
    rays=audit(plan.conn,E,list(order),False)
    bad=[r for r in rays if not r[1]and r[2]<=0]
    assert not bad,(i,bad)
    status(i,{c:len(t)for c,t in V.items()},len(rays),monotonic()-start)
    tag=str(i)+'_'+'_'.join(sorted(V))+'_'+os.environ.get('PENT_IMPL','native')+'0'
    J,P=push(plan.conn,V,order,tag=tag if len(order)>=6 else None)
    return dict(id=i,style=plan.style,order=order,rays=len(rays),bad=bad,counts={c:len(t)for c,t in V.items()},
                b={c:{str(h):str(t)for h,t in q.items()if t}for c,q in J.items()},profile=P,seconds=round(monotonic()-start,2))
def dest(i):return results/f'v20r01pent_{i:02}.json'
def job(i,cols=None,verify=False):
    row=inventory()[i];p=dest(i)
    assert not row['k']
    obj=json.loads(p.read_text(encoding='utf8'))if p.is_file()else dict(id=i,b={},runs=[])
    missing=[c for c in (cols or sorted(row['counts']))if c not in obj['b']]
    if missing:
        T=work(i,missing)
        if verify:
            ref=json.loads(original.dest(i).read_text(encoding='utf8'))['b']
            assert T['b']=={c:ref[c]for c in missing}
        obj['b'].update(T.pop('b'));obj['runs'].append(T)
        tmp=p.with_suffix('.part')
        tmp.write_text(json.dumps(obj,indent=1)+'\n',encoding='utf8')
        tmp.replace(p)
        status('finished',i,missing,T['seconds'])
        cacheclear();gc.collect()
    return obj
if __name__=='__main__':
    import sys
    for k in sys.argv[1:]:
        j,*cols=k.split(',')
        if j.startswith('verify'):
            i=int(j[6:]);ans=work(i,cols)
            path=original.dest(i)if i in (0,3)else dest(i)
            ref=json.loads(path.read_text(encoding='utf8'))['b']
            assert ans['b']=={c:ref[c]for c in (cols or ref)}
            status('verified',i,cols,ans['seconds'])
            gc.collect()
        else:job(int(j),cols,verify=int(j) in(0,3))
