"""Forest sector of mixed masses 13,15 in the first three colours."""
import gc
import json
import sys
import time
from collections import defaultdict
import sympy as sy
from v20treecalc import (cases, sectors, normalise, vectors, Stage, Set, forward,
                         coefficients, zero, mzv, Geometry, results, sumrows, ctx)
from v20rayaudit import audit
from v20jfull_compact import compact
from v20jseven_path import shifted
from v20jthirteen_fast import fast,compact2
from v20lastpath import search0
from v20fraction import FractionChart
from v20star import Star
from v20last import close, jobs, eye, deg
from v20jetdbl_general import close as general_close
from v20jetdbl_general_prepare import terminal,roots

LABELS=("FFF","FFA","FAA")
MASKS=((13,15),(13,15,15))
STATUS=results/'v20jthirteen_status.json'


def selected(key):
    I,p,J=key
    return I in MASKS and len(p)<=2 and p not in ((0,2),(1,3))


def groups():
    G=defaultdict(dict)
    for c in range(3):
        for key,data in cases(c).items():
            if selected(key):
                G[key][c]=data
    return G


def path(c):
    return results/f'v20jthirteen_{LABELS[c]}.json'


def rowkey(v):
    return tuple(v["I"]),tuple(v["edges"]),tuple(v["J"])


def load(c):
    p=path(c)
    if not p.exists():
        return {}
    rows=json.loads(p.read_text(encoding='utf8'))['rows']
    assert len(set(map(rowkey,rows)))==len(rows)
    return {rowkey(v):v for v in rows}


def write(c,bank,total,finish=False):
    rows=[v for k,v in sorted(bank.items())]
    assert set(bank)<=set(total)
    data=dict(label=LABELS[c],mask=13,powers=list(range(-5,2)),
              complete=set(bank)==set(total),rows=rows)
    if finish or data['complete']:
        data['total']=sumrows(rows)
    p=path(c)
    tmp=p.with_suffix('.new')
    tmp.write_text(json.dumps(data,indent=2)+'\n',encoding='utf8')
    tmp.replace(p)


def audit0(D,E,order):
    q=audit(D,E,list(order),show=False)
    bad=[v for v in q if v[1]==0 and v[2]<=0]
    if bad:
        raise ArithmeticError(('unregulated',bad))
    return dict(rays=len(q),unregulated=bad)


def evaluate(D,X,order,last=False,show=False):
    from v20jseven import rank
    # Find exact colour relations after the rational changes, independently of earlier cancellations.
    assert all(v.prec>len(order)+2 for E in X.values() for v in E.values())
    H={c:[(j,k,(),r,0) for k,v in E.items() for j,r in enumerate(v.coeffs()) if r and j<=len(order)+2] for c,E in X.items()}
    dep=rank(H)
    T={c:v for c,v in X.items() if c not in dep}
    V=integral(D,T,order,last,show) if T else {}
    for c,w in dep.items():
        V[c]={i:sy.expand(sum((sy.Rational(str(z))*V[k].get(i,0) for k,z in w.items()),sy.S.Zero)) for i in range(-len(order)-1,2)}
    return V


def integral(D,X,order,last=False,show=False):
    d=len(order)
    N=d+2
    Z=mzv(N)
    A={c:vectors(E,N) for c,E in X.items()}
    assert all(w.prec>N for E in X.values() for w in E.values())
    C=Z.base
    A={c:compact2(compact(B,D),D) if len(B)>350 else B for c,B in A.items()}
    for i,j in enumerate(order):
        L=Stage(D,order[i:])
        k=Set(D).lookup.get(L.x0)
        drop=k is None or all(u[k]>=0 for B in A.values() for u in B)
        if show:
            print("stage",j,L.n,L.s,[len(B) for B in A.values()],L.flags,flush=True)
        if max(len(B) for B in A.values())*L.n>400000:
            raise OverflowError(('chart growth',j,L.n,len(next(iter(A.values())))))
        if i==d-1 and last:
            L.E=eye(L.dim)
            L.out=zero(L.dim,1)
            L.outconn={f:None for f in D if not deg(f)[j]}
            out={}
            for c,B in A.items():
                h=terminal(B,L) if B else zero(N+1,L.dim)
                lead=next((i for i,r in enumerate(h.tolist()) if any(r)),N+1)
                if L.s>3 or N-lead>6 or (L.n>30 and set(roots(L))=={0,-1,1}):
                    out[c]=normalise(general_close(L,C,Z,h,show=show),d)
                else:
                    out[c]=normalise(close(L,C,Z,h),d)
            return out
        D,C=L.advance(C,Z,drop)
        for c in tuple(A):
            B=A.pop(c)
            W=fast(B,L) if B else {}
            if len(W)>350 and i<d-1:
                W=compact2(compact(W,D),D)
            A[c]=W
            del B,W
    out={}
    for c,B in A.items():
        for k in B:
            assert all(not u or len(f)==1 for u,f in zip(k,Set(D).keys))
        V=sum(B.values(),zero(N+1,C.nrows()))
        out[c]=normalise(coefficients(V,C,Z,N),d)
    return out


class ShiftedStar(Star):
    def lean(self,T):
        D,E=super().lean(T)
        return shifted(self,D,E)


class ShiftedFraction(FractionChart):
    def lean(self,T):
        D,E=super().lean(T)
        return shifted(self,D,E)


class RatioStar(Star):
    pair=(2,3)
    def lean(self,T):
        from v20jthirteen_axes import axis
        D,E=super().lean(T)
        return axis(D,E,self.pair,self.vars)


class RatioFraction(FractionChart):
    pair=(2,3)
    def lean(self,T):
        from v20jthirteen_axes import axis
        D,E=super().lean(T)
        return axis(D,E,self.pair,self.vars)


class ParentFraction(RatioFraction):
    pair=(1,9)


class ShiftParentFraction(ShiftedFraction):
    pair=(1,9)
    def lean(self,T):
        from v20jthirteen_axes import axis
        D,E=super().lean(T)
        return axis(D,E,self.pair,self.vars)


class BothFractions(RatioFraction):
    def lean(self,T):
        from v20jthirteen_axes import axis
        D,E=super().lean(T)
        # x+y+L is the detector precision. Split L from its own parent
        # after the r,s leaf ratio. The second fraction has index >=7.
        j,k,i=self.walk[0]
        assert 7+j>=7 and k in (2,3) and i in (0,1)
        return axis(D,E,(i,7+j),self.vars)


class DualStar(ShiftedStar):
    pair=(0,8)
    def lean(self,T):
        from v20jthirteen_axes import axis
        D,E=super().lean(T)
        return axis(D,E,self.pair,self.vars)


def chart(key,T,sector,data):
    X={}
    for c,raw in data.items():
        R=T(*key,sector)
        D,E=R.lean(R.expression(c,raw))
        X[c]=(R,D,E)
    return X


def solve(key,data,kind=None,show=False):
    I,p,J=key
    if kind is None:
        kind=FractionChart if 4 in p and (len(p)==2 or 14 in J) else Star
    paths=dict(jobs)
    out={c:dict(I=I,edges=p,J=J,count=len(v),id=v[0][-1],method=kind.__name__,
                forest=[],audit=[],b=defaultdict(int)) for c,v in data.items()}
    for sector in ((0,) if getattr(kind,'single',False) else sectors(p)):
        X=chart(key,kind,sector,data)
        blocks=defaultdict(dict)
        for c,(R,D,E) in X.items():
            ratio_axis=getattr(kind,'pair',(None,None))[1]
            def valid(o):
                return ratio_axis is None or ratio_axis in o
            opts=[v for v in R.paths(D) if valid(v[1]) and min(v[0])>0]
            last=False
            if opts:
                order=opts[0][1]
            elif key in paths and kind==FractionChart:
                order=paths[key]
                last=True
            else:
                choices=[v for v in search0(D,R.vars) if not v[0] and v[2]==1 and v[4][-1]==2 and min(v[4])>0 and valid(v[-2])]
                if not choices:
                    raise NotImplementedError((key,kind.__name__,sector,c))
                order=choices[0][-2]
                if kind is RatioFraction:
                    preferred={((1,4),(6,)):(11,3,4,0,8,1), ((3,4),(14,)):(3,11,4,0,10,1),
                               ((3,4),(5,)):(4,11,3,1,0,10)}.get((p,J))
                    if preferred in [v[-2] for v in choices]:
                        order=preferred
                if kind in (ParentFraction,ShiftParentFraction):
                    preferred={(6,):(3,11,4,9,0,1),(6,14):(11,9,0,3,2,4),
                               (6,7):(3,11,2,9,1,4)}.get(J)
                    if preferred in [v[-2] for v in choices]:
                        order=preferred
                if kind is BothFractions:
                    preferred={((1,4),(6,)):(11,3,8,4,0,1), ((3,4),(5,)):(4,11,3,10,0,1)}.get((p,J))
                    if preferred in [v[-2] for v in choices]:
                        order=preferred
                last=True
            out[c]['forest'].append(order)
            out[c]['audit'].append(audit0(D,E,order))
            if last:
                out[c]['method']+='+last'
            signature=tuple((k,int(v[0,0])) for k,v in sorted(D.items()))
            blocks[order,last,signature][c]=E
        for (order,last,signature),A in blocks.items():
            D=X[next(iter(A))][1]
            if show:
                print('using',kind.__name__,sector,order,last,flush=True)
            V=evaluate(D,A,order,last,show)
            for c,row in V.items():
                for i,z in row.items():
                    if z:
                        out[c]['b'][str(i)]+=z
    for v in out.values():
        v['b']={i:str(sy.expand(z)) for i,z in v['b'].items() if sy.expand(z)}
    return out


def decompose(key,data,show=False):
    I,p,J=key
    a,b=J
    h=b^a
    assert (a&b)==a and h.bit_count()==1
    r=h.bit_length()-1
    T={c:[(j,tuple(q-int(i==r)for i,q in enumerate(x)),d,v,m) for j,x,d,v,m in raw] for c,raw in data.items()}
    if p==(2,4) and J==(6,7):
        # S7-S6=x0. The x0-divided numerator coincides with the independent
        # J=7 group including its full b polynomial, but carries a different id.
        from collections import Counter
        dst=(I,p,(b,))
        def signature(A):
            return Counter((j,x,d,str(v)) for j,x,d,v,m in A)
        assert all(signature(T[c])==signature(cases(c)[dst]) for c in T)
        Y=solve((I,p,(a,)),T,kind=ParentFraction,show=show)
        Z={c:load(c).get(dst) for c in T}
        if not all(Z.values()):
            Z=solve(dst,T,show=show)
    else:
        Y=solve((I,p,(a,)),T,show=show)
        Z=solve((I,p,(b,)),T,show=show)
    for c,V in Y.items():
        W=Z[c]
        V['J']=J
        V['method']='partial:'+V['method']+'-'+W['method']
        V['forest']+=W['forest']
        V['audit']+=W['audit']
        D={k:sy.expand(sy.sympify(V['b'].get(k,'0'))-sy.sympify(W['b'].get(k,'0'))) for k in set(V['b'])|set(W['b'])}
        V['b']={k:str(D[k])for k in sorted(D,key=int)if D[k]}
    return Y


def split_leaf(key,data,show=False):
    from v20jthirteen_leaf import LeafOnly, LeafExternal
    a=solve(key,data,kind=LeafOnly,show=show)
    b=solve(key,data,kind=LeafExternal,show=show)
    for c,v in a.items():
        v['method']='leaf:'+v['method']+'+'+b[c]['method']
        v['forest']+=b[c]['forest']
        v['audit']+=b[c]['audit']
        x,y=v['b'],b[c]['b']
        f={k:sy.expand(sy.sympify(x.get(k,'0'))+sy.sympify(y.get(k,'0'))) for k in set(x)|set(y)}
        v['b']={k:str(f[k])for k in sorted(f,key=int)if f[k]}
    return a


def route(key,data,show=False):
    I,p,J=key
    if (p,J) in {((0,4),(5,)), ((0,4),(5,7)), ((0,4),(5,13)), ((1,),(3,7)),
                 ((1,),(7,)), ((1,4),(12,13)), ((4,),(6,7)), ((4,),(6,14))}:
        return raw_ray(key,data,show=show)
    if p==(3,4) and J in ((14,),(5,)):
        return solve(key,data,kind=RatioFraction,show=show)
    if p==(1,2) and J==(14,):
        return solve(key,data,kind=RatioStar,show=show)
    if p==(1,4) and J==(6,):
        return solve(key,data,kind=BothFractions,show=show)
    if p==(1,2) and J==(6,14):
        return solve(key,data,kind=DualStar,show=show)
    if len(J)==2 and ((J==(6,14) and p in ((0,),(2,))) or (4 in p and len(p)==2 and J in ((5,7),))):
        return decompose(key,data,show)
    if p==(1,) and J==(6,14):
        return solve(key,data,kind=ShiftedStar,show=show)
    if p==(2,4) and J==(6,):
        return solve(key,data,kind=ParentFraction,show=show)
    if p==(2,4) and J==(6,7):
        return decompose(key,data,show)
    if p==(2,4) and J==(6,14):
        return solve(key,data,kind=ShiftParentFraction,show=show)
    return solve(key,data,show=show)


def raw_ray(key,data,scaled_mode=False,show=False):
    from v20jseven_path import paths
    from v20tree import initial,scaled,exact,Rat
    I,p,J=key
    D={f:exact(t)for f,t in (scaled if scaled_mode else initial)(*key).items()}
    vars=tuple(range(5))+tuple(7+i for i in p)
    cand=paths(D,vars)
    if not cand:raise NotImplementedError(('Schwinger',key))
    last,order,cost=cand[0]
    assert all(data[c]==cases(c)[key] for c in data)
    X={c:{a:Rat(q.coeffs()) for a,q in Set(D).input(*key,order,c,scale=scaled_mode).items()} for c in data}
    au={c:audit0(D,E,order) for c,E in X.items()}
    if show:print('Schwinger',scaled_mode,order,cost,flush=True)
    V=evaluate(D,X,order,last,show)
    return {c:dict(I=I,edges=p,J=J,count=len(data[c]),id=data[c][0][-1],
                   forest=[order],audit=[au[c]],method=('scaled' if scaled_mode else 'original')+('+last' if last else ''),
                   b={str(i):str(z)for i,z in w.items()if z}) for c,w in V.items()}


def main():
    ctx.cap=max(ctx.cap,14)
    if '--trace' in sys.argv:
        import faulthandler
        faulthandler.dump_traceback_later(45,repeat=True)
    G=groups()
    tables=[load(c) for c in range(3)]
    if all((results/f'v20jetF13_jr_{n}.json').exists() for n in LABELS):
        from v20jthirteen_merge import supplement
        for c,table in enumerate(tables):
            for key,v in supplement(G,c).items():
                if key in table:
                    assert table[key]==v
                else:
                    table[key]=v
    expected=[{k for k in G if c in G[k]} for c in range(3)]
    assert sum(len(x) for x in expected)==289
    assert sum(len(r) for block in G.values() for r in block.values())==23410
    t=time.monotonic()
    missing=[]
    order=sorted(G,key=lambda k:(len(k[1]),sum(len(d)for d in G[k].values()),k))
    if '--broad' in sys.argv:
        order.sort(key=lambda k:(4 in k[1],len(k[-1]),k[0],k[1]))
    run_order=list(enumerate(order))
    if '--order' in sys.argv:
        run_order=[run_order[int(x)]for x in sys.argv[1:]if x.isdigit()]
    for i,key in run_order:
        data={c:v for c,v in G[key].items() if key not in tables[c]}
        if '--selected' in sys.argv and i not in [int(x)for x in sys.argv[1:] if x.isdigit()]:
            continue
        if '--one' in sys.argv and len(key[1])>1:
            continue
        if '--two' in sys.argv and len(key[1])!=2:
            continue
        if '--chain' in sys.argv and (4 not in key[1] or len(key[1])!=2):
            continue
        if '--plain' in sys.argv and (4 in key[1] or len(key[1])!=2):
            continue
        if not data:
            continue
        now=time.monotonic()
        print(i,key,'start',sum(map(len,data.values())),flush=True)
        try:
            if '--both' in sys.argv:
                solved=solve(key,data,kind=BothFractions,show='--show' in sys.argv)
            elif '--leaf' in sys.argv:
                solved=split_leaf(key,data,'--show' in sys.argv)
            elif '--raw' in sys.argv or '--scaled' in sys.argv:
                solved=raw_ray(key,data,'--scaled' in sys.argv,'--show' in sys.argv)
            else:
                solved=route(key,data,'--show' in sys.argv)
        except Exception as exc:
            print('defer',key,repr(exc),flush=True)
            missing.append([key,repr(exc)])
            STATUS.write_text(json.dumps(missing,indent=2)+'\n',encoding='utf8')
            continue
        for c,v in solved.items():
            tables[c][key]=v
            write(c,tables[c],expected[c])
        print(i,key,'ok',round(time.monotonic()-now,2),'total',round(time.monotonic()-t,2),flush=True)
        gc.collect()
    for c,B in enumerate(tables):
        write(c,B,expected[c],True)
    absent=[(c,k,len(G[k][c])) for c in range(3) for k in sorted(expected[c]-set(tables[c]))]
    status=dict(complete=not absent,missing=absent,deferred=missing,rows_left=sum(x[2] for x in absent))
    STATUS.write_text(json.dumps(status,indent=2)+'\n',encoding='utf8')
    print('missing',len(absent),[len(v)for v in tables],flush=True)


if __name__=='__main__':
    main()
