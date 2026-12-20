"""K units for the measured 01 four-parton jet, one 023 and one/two 0123 poles."""
import sys,json,time,gc,traceback
from collections import defaultdict,Counter
from functools import lru_cache
from math import prod,factorial
import sympy as sy
from flint import ctx,fmpq as Q,fmpq_series as Rat,fmpq_poly as Poly
from v20rfour import degree,group_rows,results
from v20jet4 import ang
from v20jetsch import tensors,gamma,powers
from v20tree import plus,fkey,initial,scaled,exact,ring,Set
import v20jthirteen as jt
from v20jseven_path import paths
from v20jseven import rank
from v20jthirteen_fast import compact2
ctx.cap=13
ctx.threads=1
MASKS=((13,15),(13,15,15))
EXCL=((0,3,4),(1,2,4))
DOUBLE=((0,2),(1,3),(0,1,2),(0,1,3))
source=results/'v20rfthirteen_inputs.jsonl.gz'
def subset(I,D):
    if tuple(I) not in MASKS:return None
    p=tuple(i for i,w in enumerate(D)if w<0)
    return None if p in EXCL else p
def collect():
    from v20input import save_lines
    def selected():
        for idx,(I,J,P) in enumerate(group_rows(1)):
            if I not in MASKS:continue
            rows=defaultdict(list)
            for row in P:
                p=subset(I,row[3])
                if p is not None:rows[p].append(row)
            for p,U in sorted(rows.items()):
                yield idx,I,p,J,U
    save_lines(source,selected())
def cases():
    import gzip
    with gzip.open(source,'rt',encoding='utf8')as f:
        for line in f:
            idx,I,p,J,U=json.loads(line)
            data=defaultdict(list)
            for c,b,X,D,n,q in U:
                data[c].append((b,tuple(X),tuple(D),Q(n,q),idx))
            yield (tuple(I),tuple(p),tuple(J)),data
def expr(R,data):
    U=defaultdict(Rat)
    ik=R.K.lookup[fkey(R.norm)]
    coeff=defaultdict(Rat)
    for j,X,D,v,idx in data:
        coeff[X,D]+=Rat([0]*j+[v])
    for (X,D),P in coeff.items():
        a=len(R.I)-sum(D)
        c,h=R.bare(X,tuple(max(-2,t)for t in D),a-3)
        for j,i,_ in R.walk:
            k=-D[j]
            if k<=2:continue
            u,v=R.K.product([(R.z[i],k-2),(R.L[i],k-2),(R.w[i],2-k)])
            h=plus(h,v);c*=u/factorial(k-1)
        B=list(h);B[ik]+=degree(R.I,R.J,X)
        p=P*c*Rat(gamma(a).coeffs())
        for k,y in R.angavg(D,a-3).items():U[plus(B,k)]+=p*y
    return {k:p for k,p in U.items()if p}
def raw(key,data,scale=False):
    I,p,J=key
    Z=defaultdict(Poly)
    for j,X,D,v,idx in data:
        a=len(I)-sum(D)
        e=list(X)+[0]*8
        for i,k in enumerate(D):
            l,r=ang[i];e[l]-=k;e[r]-=k
            if k<0:e[7+i]=-k-1;v/=factorial(-k-1)
        e[0]+=4-a;e[1]+=4-a
        c=Poly([0]*j+[v])*gamma(a)
        for m,n,T,w in tensors((15,)*len(I)if scale else I,p,D):
            for h,g in T.terms():
                Z[plus(e,tuple(map(int,h))),m,n,degree(I,J,X),3+X[1]-len(I)if scale else 0]+=w*c*g
    D={f:exact(t)for f,t in (scaled if scale else initial)(*key).items()}
    R=Set(D);U,F,W,v=powers(I,p,J,scale)
    A=1+ring().gens()[4]
    ix=[R.lookup.get(k)for k in v]
    @lru_cache(None)
    def base(m,n,d,r):
        return R.product(W+[(U,m),(F,n),(W[0][0],d),(A,r)])
    Y=defaultdict(Rat)
    for (e,m,n,d,r),w in Z.items():
        if not w:continue
        g,k=base(m,n,d,r)
        h=list(k)
        for i,t in enumerate(e):
            if t:h[ix[i]]+=t
        Y[tuple(h)]+=Rat(w.coeffs())*g
    return D,{k:v for k,v in Y.items()if v}
def method(k):
    I,p,J=k;J=tuple(sorted(set(J)))
    if p in ((1,),(0,1),(1,2))and J in ((7,),(3,7),(5,7),(6,7)):return 'parents'
    if (p,J) in {((0,4),(5,)), ((0,4),(5,7)), ((0,4),(5,13)), ((1,),(3,7)),
                 ((1,),(7,)), ((1,4),(12,13)), ((4,),(6,7)), ((4,),(6,14))}:
        return 'raw'
    if p==(3,4):return jt.RatioFraction
    if p==(1,2) and J==(14,):return jt.RatioStar
    if p==(1,4) and J==(6,):return jt.BothFractions
    if p==(1,2) and J==(6,14):return jt.DualStar
    if p==(1,) and J==(6,14):return jt.ShiftedStar
    if p==(2,4) and J==(6,):return jt.ParentFraction
    if p==(2,4) and J==(6,14):return jt.ShiftParentFraction
    return jt.FractionChart if 4 in p and (len(p)==2 or 14 in J) else jt.Star
@lru_cache(None)
def template():
    return {jt.rowkey(row):row for row in json.loads((results/'v20jthirteen_FAA.json').read_text())['rows']}
def valid(D,order):
    from v20jetr import deg,split,reduce1
    from v20connection import flags
    K=frozenset(k for k in D if len(k)>1)
    for i,j in enumerate(order):
        if any(deg(k)[j]>1 for k in K):return None
        active=[split(k,j)for k in K if deg(k)[j]]
        if not active:return None
        if any(t!=1 for r in flags(active,order[i+1:])for n,t in r):
            if i==len(order)-1:return True
            return None
        K=reduce1(K,j)
        if K is None:return None
    return False
def route(k,D,M):
    I,p,J=k;J=tuple(sorted(set(J)))
    r=template().get((I,p,J))
    name=M if isinstance(M,str)else M.__name__
    if not (p==(2,4)and not J)and r and r['method'].split('+')[0]==('original' if M=='raw'else name):
        order=tuple(r['forest'][0])
        last=valid(D,order)
        if last is not None:return order,last
    pairs=getattr(M,'pair',(None,None))
    var=tuple(range(5))+tuple(j+7 for j in p)
    paths0=[(o,t)for t,o,cost in paths(D,var) if pairs[1] is None or pairs[1] in o]
    if not paths0:raise NotImplementedError((k,name))
    return paths0[0]

def leaf_first(D,var):
    """Eliminate the 23 transfer before introducing any energy resultants."""
    from v20raychoose import next_all
    K=frozenset(f for f in D if len(f)>1)
    pair=next_all(K,11)
    if pair:
        _,W=pair
        for last,tail,cost in paths(W,tuple(i for i in var if i!=11)):
            order=(11,*tail)
            if valid(D,order)==last:return order,last
    raise NotImplementedError(('leaf-first transfer',var))
def integral(D,X,order,last=False,show=False,extra=0,triangle=False):
    from v20jthirteen import (mzv,vectors,compact,Stage,eye,zero,deg,terminal,roots,normalise,
                               general_close,close,fast,coefficients)
    from v20jseven_forward import fast as left,bivariate
    from v20rfpush import fast_mat,few
    d=len(order)
    N=d+1+extra
    Z=mzv(N)
    A={c:vectors(E,N) for c,E in X.items()}
    assert all(w.prec>N for E in X.values() for w in E.values())
    C=Z.base
    
    for i,j in enumerate(order):
        if triangle and j==0:
            from v20jetF13_direct import project
            A={c:project(v,D)for c,v in A.items()}
        if triangle=='fifth' and i in (3,4):
            a,r=ring().gens()[7:9]
            k=fkey(a*r+r+1 if i==3 else r+1)
            if k not in D:
                D[k]=zero(C.nrows())
                ix=Set(D).lookup[k]
                A={c:{t[:ix]+(0,)+t[ix:]:w for t,w in B.items()}for c,B in A.items()}
        if d-i<=4:
            A={c:few(v,D,order[i:])if len(v)>160 else v for c,v in A.items()}
        L=Stage(D,order[i:])
        k=Set(D).lookup.get(L.x0)
        drop=k is None or all(u[k]>=0 for B in A.values() for u in B)
        if show:
            print("stage",j,L.n,L.s,[len(B) for B in A.values()],L.flags,round(time.monotonic()-start,2),flush=True)
        if max(len(B) for B in A.values())*L.n>600000:
            raise OverflowError(('chart growth',j,L.n,len(next(iter(A.values())))))
        if i==d-1 and last:
            L.E=eye(L.dim)
            L.out=zero(L.dim,1)
            L.outconn={f:None for f in D if not deg(f)[j]}
            out={}
            for c,B in A.items():
                h=terminal(B,L) if B else zero(N+1,L.dim)
                lead=next((i for i,r in enumerate(h.tolist()) if any(r)),N+1)
                if L.s>3 or N-lead>6 or set(roots(L))=={0,-1,1}:
                    out[c]=normalise(general_close(L,C,Z,h,show=show),d+extra)
                else:
                    out[c]=normalise(close(L,C,Z,h),d+extra)
            return out
        if triangle=='fifth' and i==4:
            D=L.connection()
            C=L.boundary(C,Z)
            L.E=eye(L.dim);L.out=C;L.outconn=D
        else:D,C=L.advance(C,Z,drop)
        for c in tuple(A):
            B=A.pop(c)
            packed_tail=i==d-2 and L.n>=20 and len(B)>15
            if i==d-2 and not packed_tail:B=bivariate(B,L.D,L.order)
            if packed_tail or (3<=d-i<=5 and len(B)>60):
                W=fast_mat(B,L,N+1,1,False,5)
            else:W=(left if i in (d-3,d-2) else fast)(B,L) if B else {}
            if len(W)>350 and i<d-1:
                W=compact2(compact(W,D),D)
            A[c]=W
            del B,W
    out={}
    for c,B in A.items():
        for k in B:
            assert all(not u or len(f)==1 for u,f in zip(k,Set(D).keys))
        V=sum(B.values(),zero(N+1,C.nrows()))
        out[c]=normalise(coefficients(V,C,Z,N),d+extra)
    return out


def valdict(V):
    return {str(i):str(z)for i,z in sorted(V.items())if z and i<=0}
def solve(key,data,M=None,show=False):
    M=M or ('pair' if key[1]==(4,) else method(key))
    name=M if isinstance(M,str)else M.__name__
    if M=='columns':
        return columns(key,data,show)
    if M=='chain':
        assert 4 in key[1] and len(key[1])==2
        M=jt.FractionChart
    if M=='triple':
        from v20rfthirteen_triple import solve as triple
        return triple(key,data,show)
    if M=='decompose':
        from v20rfthirteen_split import split
        return split(key,data,show)
    dep=rank(data)
    A={c:u for c,u in data.items()if c not in dep}
    Y={};geometry={}
    if M=='parents' or not isinstance(M,str):
        from copy import copy
        base=(jt.Star if M=='parents' else M)(*key)
    for c,w in A.items():
        if M=='pair':
            from v20rfthirteen_pair import build
            D,E=build(key,w)
        elif isinstance(M,str)and M!='parents':
            D,E=raw(key,w,M=='scaled')
        else:
            R=copy(base)
            D,E=R.lean(expr(R,w))
        geometry[c]=D
        Y[c]=E
    D={f:m for G in geometry.values()for f,m in G.items()}
    for c,G in geometry.items():
        if D==G:continue
        assert all((not m and f not in G)or m==G[f]for f,m in D.items())
        lookup=Set(G).lookup
        indices=[lookup.get(f)for f in Set(D).keys]
        Y[c]={tuple(e[i] if i is not None else 0 for i in indices):w for e,w in Y[c].items()}
    var=tuple(range(5))+(()if M=='pair' else tuple(7+j for j in key[1]))
    from v20rfthirteen_beta import reduce,quotient
    D1,Y1,V1,Q1,ops=reduce(D,Y,var)
    if M=='parents':
        from v20rfthirteen_axes import normalize
        T={}
        for c,y in Y1.items():
            G,t,free=normalize(D1,y,V1,key[1])
            if T:assert G==G0
            T[c]=t;G0=G
        D1,Y1=G,T
        order=tuple(v for v in (3,7,8,0,2,9,4)if v in free)
        last=valid(D1,order)
        if last is None:
            choices=[t for t in paths(D1,tuple(sorted(free+(1,))))if 1 not in t[1]]
            if not choices:raise NotImplementedError((key,name,ops))
            last,order,_=choices[0]
        D,Y=D1,Y1
    elif name=='chain' and 11 in V1:
        D,Y=D1,Y1
        order,last=leaf_first(D,V1)
    elif ops or M=='pair':
        choices=paths(D1,V1)
        ratio=getattr(M,'pair',(None,None))[1]
        if ratio in V1:choices=[v for v in choices if ratio in v[1]]
        if not choices:raise NotImplementedError((key,name,ops))
        last,order,_=choices[0]
        D,Y=D1,Y1
    else:
        order,last=route(key,D,M)
    extra=len(ops)+int(M=='pair')
    d=len(order)+extra
    E={t:1 for y in Y.values()for t in y}
    au=jt.audit0(D,E,order) if E else dict(rays=0)
    if show:print(name,order,last,len(E),au,flush=True)
    Y={c:compact2(y,D) if len(y)>70 else y for c,y in Y.items()}
    H={c:[(j,e,(),a,0)for e,w in v.items()for j,a in enumerate(w.coeffs()) if a and j<=d+1] for c,v in Y.items()}
    sub=rank(H)
    V=integral(D,{c:E for c,E in Y.items()if c not in sub},order,last,show,extra)if len(sub)<len(Y)else {}
    for c,w in sub.items():
        V[c]={i:sy.expand(sum((sy.Rational(str(z))*V[k].get(i,0)for k,z in w.items()),sy.S.Zero))for i in range(-d-1,1)}
    for h,g in Q1:
        if not h or not g:continue
        f=quotient(h,g,d+1)
        V={c:{i:sy.expand(sum(v*f[i-j]for j,v in z.items()if j<=i))for i in range(-d-1,1)}for c,z in V.items()}
    for c,w in dep.items():
        V[c]={i:sy.expand(sum((sy.Rational(str(z))*V[k].get(i,0)for k,z in w.items()),sy.S.Zero))for i in range(-d-1,1)}
    return dict(method=name,order=order,last=last,beta=ops,slopes=Q1,rays=au['rays'],b={str(c):valdict(z)for c,z in sorted(V.items())})
def columns(key,data,show=False):
    """Save each independent colour before moving on to the next one."""
    from hashlib import sha256
    code=sha256(repr((key,sorted(data.items()))).encode("ascii")).hexdigest()[:20]
    bank=results/f'v20rfthirteen_columns_{code}.json'
    solved=json.loads(bank.read_text('utf8'))if bank.exists()else {}
    dep=rank(data);V={}
    for c in sorted((c for c in data if c not in dep),key=lambda c:len(data[c])):
        if str(c)not in solved:
            print('independent colour',c,len(data[c]),flush=True)
            A={c:data[c]}
            if key[1]==(2,4) and set(key[2])=={6,7}:
                from v20rfthirteen_split import split
                ans=split(key,A,show)
            else:ans=solve(key,A,show=show)
            solved[str(c)]=ans
            emit(bank,solved)
        V[str(c)]=solved[str(c)]['b'][str(c)]
    for c,Q in dep.items():
        X={j:sy.expand(sum(sy.Rational(str(q))*sy.sympify(V[str(k)].get(str(j),'0')) for k,q in Q.items()))for j in range(-7,1)}
        V[str(c)]=valdict(X)
    return dict(method='columns',table=bank.name,b=V)
def emit(path,content):
    tmp=path.with_suffix('.new');tmp.write_text(json.dumps(content,indent=1)+'\n',encoding='utf8');tmp.replace(path)
start=time.monotonic()
def main():
    import argparse
    ap=argparse.ArgumentParser()
    ap.add_argument('--collect',action='store_true');ap.add_argument('--show',action='store_true')
    ap.add_argument('--edges',type=int,nargs='*');ap.add_argument('--ids',type=int,nargs='*')
    ap.add_argument('--limit',type=int);ap.add_argument('--reverse',action='store_true')
    ap.add_argument('--seconds',type=float,help='stop before the next group when the elapsed time is reached')
    ap.add_argument('--max-rss',type=int,help='local memory limit in MiB, preserving completed groups')
    ap.add_argument('--method');ap.add_argument('--p',type=int,nargs='*')
    args=ap.parse_args()
    if args.max_rss:
        from v20rfguard import guard
        guard(args.max_rss)
    if args.collect or not source.exists():collect()
    M=getattr(jt,args.method,args.method)if args.method else None
    path=results/'v20rfthirteen_rows.json'
    tab=json.loads(path.read_text('utf8'))if path.exists()else {}
    selected=[]
    for k,(key,data) in enumerate(cases()):
        if str(k)in tab:continue
        if key[1]in DOUBLE:
            if M=='triple' and key[1]==(0,1,3):pass
            elif key[1]in ((0,2),(1,3))and 14 in key[2] and M in (None,'moving'):pass
            else:continue
        if args.p is not None and key[1]!=tuple(args.p):continue
        if args.edges is not None and len(key[1])not in args.edges:continue
        if args.ids is not None and k not in args.ids:continue
        selected.append((k,key,data))
    def cost(t):
        k,(I,p,J),raw=t
        thin=tuple(sorted(set(J)))
        priority=0
        if 4 in p and len(p)>1:priority+=3
        if any(x in J for x in (6,14)):priority+=4
        if p==(4,)or not J or thin==(13,):priority-=2
        if p==(0,)and all((j&1==0)==(j&4==0) for j in J):priority-=3
        if len(p)==2:priority+=2
        if p==(1,)and 7 in J:priority+=4
        if k==228:priority=-1
        return priority,len(thin),sum(map(len,raw.values()))
    selected.sort(key=cost,reverse=args.reverse)
    for k,key,data in selected[:args.limit]:
        if args.seconds is not None and time.monotonic()-start>=args.seconds:break
        count={c:len(v)for c,v in data.items()}
        print(k,key,count,'start',round(time.monotonic()-start,2),flush=True)
        t=time.monotonic()
        try:
            if key[1]in ((0,2),(1,3)):
                from v20rfthirteen_mv import run
                run([k])
                tab=json.loads(path.read_text('utf8'))
                print(k,'ok',round(time.monotonic()-t,2),flush=True)
                continue
            try:
                ans=solve(key,data,M,args.show)
            except NotImplementedError:
                if M is not None or len(set(key[-1]))!=2:raise
                ans=solve(key,data,'decompose',args.show)
        except Exception as exc:
            print('defer',k,repr(exc),flush=True)
            if args.show:traceback.print_exc()
            continue
        tab[str(k)]=dict(I=key[0],p=key[1],J=key[2],id=next(iter(data.values()))[0][-1],count=count,**ans)
        emit(path,tab)
        print(k,'ok',round(time.monotonic()-t,2),flush=True)
        gc.collect(0)
if __name__=='__main__':main()

