"""Batched exact evaluation of RV11 numerator rows."""
from v20rmv_pen import *
from v20rhard_fast import transfer,quotient,memory_guard,cacheclear,DenseStage
from v20ray import columns,rows
from flint import fmpq_poly
import psutil
def status(*a):
    print(*a,'MiB',psutil.Process().memory_info().rss//1048576,flush=True)
def push(D,V,order,verbose=True):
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
        memory_guard()
        if not A:return {},prof
        if i and N:
            skip=0
            for p in range(N):
                if any(M[a,k]for M in A.values()for a in range(nc*p,nc*(p+1))for k in range(M.ncols())):break
                skip+=1
            if skip:
                A={v:rows(y,range(nc*skip,(N+1)*nc))for v,y in A.items()}
                N-=skip;K=mzv(min(N,8));C=columns(C,range(K.r))
        if verbose:status('stage',j,C.nrows(),len(A),N,round(monotonic()-start,2))
        L=Stage(D,order[i:])
        if i+1==len(order):
            ans={}
            for p,c in enumerate(ids):
                H={v:rows(y,range(p,y.nrows(),nc))for v,y in A.items()}
                h=terminal(H,L)
                ans[c]=resolved(L,C,K,h,show=verbose)
            break
        assert all(t==1 for a in L.flags for i0,t in a),L.flags
        q=Set(D).lookup.get(L.x0)
        drop=q is None or all(u[q]>=0 for u in A)
        D,C=L.advance(C,K,drop)
        def reduce(T,keys,l):return compact(T,keys,order[i+1:])
        A,parts=transfer(A,L,N,nc,show=verbose,compact_fn=reduce)
        prof.append([j,L.n,L.s,parts,len(A),C.nrows()])
    F=pref0(N)
    out={}
    for color,S in combos.items():
        q=[sum((sy.Rational(str(v))*ans[u][i]for u,v in S.items()),sy.S.Zero)for i in range(N+1)]
        out[color]={j-N:sy.expand(sum(q[i]*F[j-i]for i in range(j+1)))for j in range(N+1)}
    return out,prof

def planned(row,mode='pen'):
    M=json.loads((results/f'v20rmv_{mode}_scan.json').read_text(encoding='utf8'))[row['id']]['best']
    if not M:raise NotImplementedError(row['id'])
    _,style,fix,(_,cost,_,order,_)=M
    return Plan(row,fix,style),order
def work(i,cols=None,verbose=True,mode='pen',opt=None):
    start=monotonic();row=inventory(mode)[i]
    plan,order=planned(row,mode)if opt is None else opt
    V=plan.make(records(row,cols))
    E={k:v for T in V.values()for k,v in T.items()}
    rays=audit(plan.conn,E,list(order),False)
    bad=[r for r in rays if not r[1]and r[2]<=0]
    assert not bad,(i,bad)
    if verbose:status(i,{c:len(t)for c,t in V.items()},len(rays))
    J,P=push(plan.conn,V,order,verbose=verbose)
    return dict(id=i,style=plan.style,order=order,rays=len(rays),bad=bad,counts={c:len(t)for c,t in V.items()},
                b={c:{str(h):str(t)for h,t in q.items()if t}for c,q in J.items()},profile=P,seconds=round(monotonic()-start,2))
def dest(i,mode='pen'):
    return results/('v20rmv_%s_int_%02d.json'%(mode,i))
def job(i,verbose=True,mode='pen',opt=None):
    path=dest(i,mode)
    obj=json.loads(path.read_text(encoding='utf8'))if path.exists()else dict(id=i,b={},runs=[])
    row=inventory(mode)[i];remaining=set(row['counts'])-obj['b'].keys()
    def go(cols):
        try:t=work(i,cols,verbose,mode,opt)
        except DenseStage:
            if len(cols)<=1:raise
            gc.collect()
            for u in range(2):go(sorted(cols)[u::2])
            return
        obj['b'].update(t.pop('b'));obj['runs'].append(t)
        tmp=path.with_suffix('.part')
        tmp.write_text(json.dumps(obj,indent=1)+'\n',encoding='utf8');os.replace(tmp,path)
        status('finished',i,list(cols),t['seconds'])
        cacheclear();gc.collect()
    if remaining:go(sorted(remaining))
    return obj
def check():
    import v20penraw as old
    reference=json.loads((results/'v20penraw_F0.json').read_text(encoding='utf8'))
    for det in range(3):
        for neg,T in old.masks('FFF',(3,11),det).items():
            row=dict(file='v20rmv_pen_00',det=det,k=0,Z=[2],neg=list(neg));A=Plan(row,0,0)
            V=A.make([('FFF',key,Poly(q.coeffs()))for key,q in T])
            order=A.scan()[0][3]
            R=push(A.conn,V,order)[0]['FFF']
            ref=reference[f'{det}_'+''.join(map(str,neg))]['b']
            assert all(not sy.expand(q-sy.sympify(ref.get(str(j),'0')))for j,q in R.items()),(det,R,ref)
            status('verified',det,neg)
if __name__=='__main__':
    import sys
    for t in sys.argv[1:]:
        if t=='check':check()
        else:job(int(t))

