"""Shared colour columns for descendants and native Euler systems in 7/15."""
from v20rfseven_batch import *
from v20rfpush import few
from v20ray import rows as gather
from v20treecalc import coefficients
from v20rayform import fkey
from v20rfseven_guard import usage
from time import monotonic
from functools import lru_cache
import os

def forward(A,L,cap,w,show,limit):
    native=int(os.getenv('V20RFSEVEN_NATIVE','0'))
    if native and len(L.order)>=native and len(A)>=100:
        from v20rthree_native import native as transport
        from v20rhard_fast import DenseStage
        try:return transport(A,L,cap-1,w,show,compact=True,limit=1450000)[0]
        except (OverflowError,ArithmeticError,DenseStage)as exc:
            if show:print('native fallback',L.j,type(exc).__name__,str(exc)[:100],flush=True)
    if os.getenv('V20RFSEVEN_PIECE'):
        from v20rfseven_piece import strong as by_lanes
        return by_lanes(A,L,cap,w,show,limit)
    if os.getenv('V20RFSEVEN_BLOCK'):
        from v20rfbeam_pack import strong as by_polynomial
        return by_polynomial(A,L,cap,w,show,limit)
    return strong(A,L,cap,w,show,limit)
def combine(E,d,rank=1):
    N=d+1
    w=len(E)
    A={}
    for j,T in enumerate(E):
        for q,r in enumerate(T if rank>1 else [T]):
            for k,v in r.items():
                if k not in A:A[k]=Mat((N+1)*w,rank)
                assert v.prec>N
                for i in range(N+1):
                    t=v[i]
                    if t:A[k][i*w+j,q]=t
    return {k:z for k,z in A.items()if z}
def advance(D,I,order,d,show,dual=False,limit=4):
    N=d+1;cap=N+1
    w=len(I)
    Z=mzv(N);C=Z.base
    if dual:C=join(Z.base,zero(1,Z.r))
    A=combine(I,d,2 if dual else 1)
    st=monotonic();signed=False
    for i,j in enumerate(order):
        if not A:return [{} for _ in I]
        remaining=order[i:]
        if len(A)>140 and len(remaining)<=4:
            A=few(A,D,remaining)
        if not A:return [{} for _ in I]
        L=Stage(D,remaining)
        k=Set(D).lookup.get(L.x0)
        drop=k is None or all(u[k]>=0 for u in A)
        if show:print('stage',j,L.n,len(A),L.s,drop,w,round(monotonic()-st,1),int(usage()[1]),flush=True)
        if len(A)*C.nrows()*w>720000:raise ArithmeticError(('stage',i,j,len(A),C.nrows(),w))
        if i+1==len(order) and any(c!=1 for u in L.flags for k,c in u):
            signed=True
            L.E=eye(L.dim);L.out=zero(L.dim,1)
            L.outconn={f:None for f in D if not deg(f)[j]}
        else:D,C=L.advance(C,Z,drop)
        if show and i+1==len(order):print('terminal rank',C.nrows(),flush=True)
        A=forward(A,L,cap,w,show,limit)
    if not signed:
        for k in A:
            for j,f in zip(k,Set(D).keys):
                if j:assert len(f)==1,(j,pp(f))
    m=sum(A.values(),zero(cap*w,L.dim if signed else C.nrows()))
    out=[]
    for u in range(w):
        h=gather(m,range(u,cap*w,w))
        if not h:out.append({});continue
        V=close(L,C,Z,h,show=show)if signed else coefficients(h,C,Z,N)
        out.append({int(j):q for j,q in normalise(V,d).items()if q})
    return out

def independent(W,cols):
    """Find a basis for the input columns, including b powers and the regulator."""
    piv={}
    for k in set().union(*(W[c]for c in cols)):
        row=[W[c].get(k)for c in cols]
        for i in range(max((len(t.coeffs())for t in row if t),default=0)):
            v=[t[i]if t else Q(0)for t in row]
            for j in sorted(piv):
                if v[j]:
                    q=v[j]
                    v=[x-q*y for x,y in zip(v,piv[j])]
            if not any(v):continue
            j=next(i for i,t in enumerate(v)if t)
            q=v[j]
            piv[j]=[t/q for t in v]
            for h in piv:
                if h!=j and piv[h][j]:
                    q=piv[h][j]
                    piv[h]=[x-q*y for x,y in zip(piv[h],piv[j])]
            if len(piv)==len(cols):break
        if len(piv)==len(cols):break
    return [cols[i]for i in sorted(piv)],{
        c:{cols[i]:sy.Rational(str(row[j]))for i,row in piv.items()if row[j]}
        for j,c in enumerate(cols)}
def sumkeys(M):
    V=defaultdict(int)
    for a,B in M:
        for j,t in B.items():V[j]+=a*t
    return {j:sy.expand(t)for j,t in V.items()if t}
def reduce4all(R,group,show,pack=5,transformed=False):
    high=R.p!=(4,)
    if high:
        from v20rfseven_pair import reduce_pair as red
        if transformed:
            from v20rfseven_prod import Plan
            op=Plan(R)
            red=lambda R,X:op.expression(X)
        order=(5,6,3,4,0,1);axis=4;extra=0
    else:
        red=reduce4
        order=(3,2,1,0);axis=2;extra=1
    n=len(order)+extra;no=tuple(i for i in order if i!=axis)
    main=[];bound=[];proof=[];start=monotonic()
    for X in group:
        D,E,G,T,var=red(R,X)
        if main:assert D0==D
        D0=D
        a=check(D,E,order)
        assert all(t[0]==[-int(i==axis)for i in order]for t in a['bad']),a
        M,W,H,m=face(D,E,G,T,axis)
        if os.getenv('V20RFSEVEN_FOLD'):
            from v20rfseven_fold import reduce0
            E=reduce0(E,D,show)
            W=reduce0(W,M,show);H=reduce0(H,M,show)
        if bound:assert M0==M
        M0=M
        V={k:Mat([[v[0,0]]])for k,v in M.items()}
        if W:assert not check(V,W,no)['bad']
        main.append(E);bound.append((H,W));proof.append(a)
        if show:print('shape',len(E),len(G),len(H),len(W),m,round(monotonic()-start,1),flush=True)
        del G
    if high and transformed:
        op.form.cache_clear();op.fixed.cache_clear()
        gc.collect()
    if any(W for H,W in bound):pole=advance(V,[W for H,W in bound],no,n-1,show)
    else:pole=[{}for _ in group]
    if any(W or H for H,W in bound):corr=advance(M,bound,no,n,show,True)
    else:corr=[{}for _ in group]
    bound.clear()
    del W,H
    gc.collect()
    base=advance(D,main,order,n,show,limit=pack)
    out=[]
    for a,g,h,p in zip(proof,base,corr,pole):
        t={i:sy.expand(g.get(i,0)+h.get(i,0)-sum(2**(j-1)*sy.zeta(j)*p.get(i-j+1,0)for j in range(2,n+2)))for i in range(-n-1,1)}
        out.append((t,p,a))
    return out
def regularall(p,K,group,show,mode='auto',limit=4):
    """Retain nested recoil partial fractions in separate fibres."""
    W=[shuffled(X)for X in group]
    ans=[[]for _ in W];details=[]
    for L in sorted(set().union(*(list(t)for t in W))):
        high=any(min(D)<-2 for v in W for I,J,X,D,r in v[L])
        raw=(mode=='raw' or high or (mode=='auto'and L==(13,)and p in ((1,),(2,))))
        if raw:
            R=Raw(p,L)
            E=[R.expression(trim(v[L]))[0]for v in W]
            D=R.D;var=R.var
            if L==(13,)and p in ((1,),(2,)):
                order={(1,):(8,1,0,4,2),(2,):(9,4,3,0,1)}[p]
            else:order=paths(D,tuple(sorted(var)))[0][1]
            method='raw'
        else:
            R=Chart(p,L,'star')
            E=[];method='star'
            Y=[R.expression(trim(v[L]))for v in W]
            J=set().union(*(z.keys()for z in Y))
            if not J:continue
            for i,t in enumerate(Y):
                for k in J-t.keys():t[k]=Rat([])
                D,V,var=R.lean(t)
                if i:assert D0==D
                D0=D;E.append(V)
            B=paths(D,var)
            if not B:
                method='shift';R0=D
                for i,V in enumerate(E):
                    D,E[i]=shifted(R.R,R0,V)
                    if i:assert D0==D
                    D0=D
                B=paths(D,var)
            assert B,(p,L,'no path')
            order=B[0][1]
            if p==(1,2) and L==(13,):
                # Removing numerator-only letters makes the path through y
                # lexicographically cheap but gives a large five-pole sum.
                order=(4,3,8,0,9,1)
        for y in E:
            audit=check(D,y,order)
            assert not audit['bad'],(p,L,order,audit)
        if show:print('regular',p,L,method,order,[len(t)for t in E],flush=True)
        for q,k in zip(ans,advance(D,E,order,len(order),show,limit=limit)):q.append((1,k))
        details.append(dict(K=L,method=method,order=order,**audit))
    return [(sumkeys(v),{},details)for v in ans]

def unit(branch,name,chosen=None,show=False,limit=False,compare=False,mode='auto',pack=4):
    G=info(branch)['groups'][name]
    p,K=tuple(G['p']),tuple(G['K'])
    if external(branch,p,K):return
    # Keep the six-dimensional 23+02/12 archive separate, so the other
    # native supports can finish independently and resume from disk.
    store='native_pair'if branch=='native'and len(p)==2 and 4 in p else branch
    out=archive(store)
    old=stored(1)if branch=='native'else {}
    ids=sorted(int(c)for c in G['by_color']if (compare or(name+'.'+str(c)not in out and name+'.'+str(c)not in old))and(chosen is None or int(c)in chosen))
    if store=='native_pair'and not compare:
        done={v['c']for v in archive('native_union').values()if name in v['components']}
        if name=='e24_jnone':
            done.update(i for i in ids if name+'.'+str(i)in archive('native_bare'+str(i)))
        ids=[i for i in ids if i not in done]
    if not ids:return
    if limit:
        while available()<=6:time.sleep(12)
    t0=monotonic()
    if 4 in p:nums,W=get(branch,name)
    else:nums,W=source(name,branch)
    if 4 not in p:W={i:trim(u)for i,u in W.items()}
    else:W={i:{k:v for k,v in u.items()if k[-1]<2 and v}for i,u in W.items()}
    basis,relations=independent(W,ids)
    print('vector',branch,name,ids,basis,[len(W[i])for i in ids],round(available(),1),flush=True)
    problem=[W[i]for i in basis]
    if not problem:computed=[]
    elif 4 in p:computed=reduce4all(Raw(p,K),problem,show,pack,mode=='source')
    else:computed=regularall(p,K,problem,show,mode,pack)
    values=dict(zip(basis,computed))
    for c in ids:
        val,res=[sumkeys((q,values[i][j])for i,q in relations[c].items())for j in (0,1)]
        Z,P=scale_values(branch,val,res)
        cert=values[c][2]if c in values else dict(linear=relations[c])
        key=name+'.'+str(c)
        obj=dict(name=name,c=c,b=Z,rho_minus1=P,audit=cert,counts=dict(nums[c]))
        if compare:
            ref=out.get(key,old.get(key))
            assert ref is not None,key
            for j in ('b','rho_minus1'):
                for k in range(-7,1):
                    delta=sy.expand(obj[j].get(k,0)-sy.sympify(ref.get(j,{}).get(str(k),0)))
                    assert not delta,(branch,key,j,k,delta)
        else:out[key]=obj
    if not compare:save(store,out)
    print('verified'if compare else 'saved',branch,name,ids,round(monotonic()-t0,1),int(usage()[1]),flush=True)

def runset(branches,only=None,cols=None,show=False,limit=False,compare=False,mode='auto',pack=4):
    for branch in branches:
        G=info(branch)['groups']
        names=only or sorted(G,key=lambda k:(len(G[k]['p']),G[k]['count']))
        for name in names:
            try:unit(branch,name,cols,show,limit,compare,mode,pack)
            except Exception as exc:
                if compare:raise
                import traceback
                print('ERROR',branch,name,repr(exc)[:200],flush=True)
                traceback.print_exc(limit=5)
            gc.collect()
if __name__=='__main__':
    import argparse
    from v20rfseven_guard import install
    install()
    p=argparse.ArgumentParser()
    p.add_argument('branches',nargs='+')
    p.add_argument('--only',nargs='+')
    p.add_argument('--cols',nargs='+',type=int)
    p.add_argument('--show',action='store_true')
    p.add_argument('--compare',action='store_true')
    p.add_argument('--limit',action='store_true')
    p.add_argument('--mode',default='auto')
    p.add_argument('--pack',default=4,type=int)
    args=p.parse_args()
    runset(**vars(args))

