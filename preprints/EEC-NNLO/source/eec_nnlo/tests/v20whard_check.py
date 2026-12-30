"""Independent checks for the RR m=1 loss of a weight.
Use integer bordered Hessians, rather than the tangent basis of v20whard.
"""
import ast,json
from collections import Counter
from itertools import product
from functools import lru_cache
from flint import fmpz_mat as Mat
from v20rfseven_guard import install
if __name__=="__main__":
    install(850)
from v20whard import plan,results,source,target,store,digest
import v20rhard_eval as E
import sympy as sy


def file(name):
    return json.loads((results/name).read_bytes())


def rebuild(row,branch):
    P={v for v in row["masks"]if v!=3}
    if branch["method"]=="folded":
        return tuple(branch["knots"])
    for edge,p in zip(branch.get("pairs",()),branch.get("chosen",()),strict=True):
        P-=set(edge)
        P.add(p)
    j=any(t&3==3 and (t>>2).bit_count()==1 for t in P)
    return tuple(sorted(t for t in P if (t>>2).bit_count()>=2))+((0,)if j else ())


def bordered(W,T,h):
    M=Mat(W)
    H=(M.transpose()*h*M).tolist()
    if not T:
        return Mat(H).det()
    n=len(H)
    return Mat([H[j]+[v[j]for v in T]for j in range(n)]+[v+[0]*len(T)for v in T]).det()


@lru_cache(None)
def replay(ids,gauge):
    # Every entry is affine in the two energies before taking determinants.
    # The largest bordered determinant is 7 by 7.
    W=[[int(t&u==u)for t in ids]for u in (12,20,24)]
    row_rank=Mat(W).rank()
    full=linear=0
    smooth=quad=False
    grid=0
    for x,y in product(range(1,9),repeat=2):
        grid+=1
        r=[x,y]
        r.insert(gauge-2,1)
        H=Mat([[0,r[0],r[1]],[r[0],0,r[2]],[r[1],r[2],0]])
        T=[]
        if len(ids)==4:
            for bit in (1,2):
                T.append([1 if k==0 else sum(z for a,z in enumerate(r,2)if k>>a&1)
                          if k&bit else 0 for k in ids])
            full=max(full,Mat(W+T).rank())
            linear=max(linear,Mat(T).rank())
        quad|=bool(bordered(W,T,H))
        smooth|=bool(bordered([p+[1]for p in W],[q+[sum(r)]for q in T],H))
    if len(ids)==2:
        rule="folded_two"
    elif full<4:
        rule="translation"
    elif linear<2:
        rule="cone"
    else:
        rule="two_linear"if row_rank==2 else "cone_linear"
    if rule in ("translation","cone"):
        return rule,row_rank,None,grid
    assert quad
    return rule,row_rank,"smooth"if smooth else "node",grid


def degrees():
    from v20input import getlines
    P=json.loads(plan.read_bytes())
    T=json.loads(target.read_bytes())
    assert T["raw_sha256"]==P["inputs"][source.name]==digest(source)
    assert T["plan_sha256"]==digest(plan)
    m=Counter()
    dims=Counter()
    source_terms=0
    traces=0
    checks=0
    for i,(r,t,(e,L))in enumerate(zip(P["groups"],T["rows"],getlines("RR"),strict=True)):
        assert r["id"]==t["id"]==i and e==r["masks"]
        k=e.count(3)
        assert t["k"]==k and lbound(L,e)
        traces+=len(L)
        ext=tuple(j for j in e if j!=3)
        A,B,D,V=E.scaled(ext,4,True)
        # The first two coordinates are energies. The remaining nonzero
        # polynomial powers count masses, and the tuple key counts sources.
        for name,F,n in zip(("A","B","D","V"),(A,B,D,V),(1,1,2,4)):
            h=0
            for q,M in F.items():
                for powers,c in M.terms():
                    if c:
                        h=max(h,sum(q)+sum(powers[2:]))
                        source_terms+=1
            assert h<=n,(i,name,h)
            dims[name,int(h)]+=1
        for b,v in zip(r["branches"],t["branches"],strict=True):
            checks+=1
            ids=rebuild(r,b)
            assert v["degree_gap"]==k-6-len(ids)
            if v["rule"]=="already_short":
                assert len(b["order"])+b["gamma_poles_max"]<=5
                continue
            assert tuple(v["mass_ids"])==ids
            rule,rank,conic,grid=replay(ids,b["gauge"])
            assert (v["rule"],v["rank_W"],v.get("conic"))==(rule,rank,conic),(i,b,v)
            m[rule,conic or "-"]+=1
    assert checks==819 and traces==1128099 and sum(m.values())==535
    assert T["cases"]==[[r,v,n]for(r,v),n in sorted(m.items())]
    return dict(branches=checks,traces=traces,degree_monomials=source_terms,
                degree_max=[[k,h,n]for(k,h),n in sorted(dims.items())],
                bordered_branches=sum(m.values()),distinct_matrices=replay.cache_info().currsize,
                grid_points_per_matrix=64,verified=m==Counter({(u,v):n for u,v,n in T["cases"]}))


def lbound(L,e):
    return all(len(m)==10 and sum(map(int,m))==len(e)-2 and j>=0 and q for c,j,m,p,q in L)


def weight(expr):
    if isinstance(expr,ast.Constant):
        assert isinstance(expr.value,int)
        return 0
    if isinstance(expr,ast.UnaryOp):
        return weight(expr.operand)
    if isinstance(expr,ast.Name):
        assert expr.id=="pi"
        return 1
    if isinstance(expr,ast.Call):
        assert expr.func.id=="zeta"and len(expr.args)==1
        return expr.args[0].value
    assert isinstance(expr,ast.BinOp)
    a,b=weight(expr.left),weight(expr.right)
    if isinstance(expr.op,ast.Mult):
        return a+b
    if isinstance(expr.op,ast.Div):
        assert b==0
        return a
    if isinstance(expr.op,ast.Pow):
        assert b==0
        return a*expr.right.value
    assert isinstance(expr.op,(ast.Add,ast.Sub))
    return max(a,b)


def grade(rows):
    hits=Counter()
    for t in rows:
        for j,x in t.items():
            if x=="0":
                continue
            v=int(j)
            w=weight(ast.parse(x,mode="eval").body)
            assert w<=5+v,(j,x)
            hits[v,w]+=1
    return dict(terms=sum(hits.values()),largest_by_order={j:max(w for i,w in hits if i==j)for j in sorted({i for i,w in hits})},
                max_weight_minus_j=max(w-j for j,w in hits))


def tables():
    out={}
    for a in ("m2","m1"):
        d=file("v20rthree_"+a+".json")
        out[a+"_entries"]=grade(v["b"]for e in d["entries"]for v in e["values"])
    sets=[]
    for name in ("v20rthree_zero","v20rhard_total","v20rhard_extra_total"):
        for t in file(name+".json")["batches"]:
            assert digest(results/t["file"])==t["sha256"]
            sets.append(file(t["file"]))
    assert len(sets)==229
    out["zero_batches"]=grade(v for t in sets for v in t["b"].values())
    for src,keys in (("v20rthree_match",("q_m1","RR_A1")),("v20rthree_B1",("q0","RR_B1"))):
        for k in keys:
            out[k]=grade(file(src+".json")[k].values())
    return out


def primitives():
    x,y,z=sy.symbols("x y z")
    planar=resonant=0
    for c in (sy.S.Zero,sy.Rational(3,2)):
        Q=x*y+c
        for m in range(2,7):
            if c:
                G=-sum(Q**(-i)*c**(i-m)for i in range(1,m))/(1-m)
            else:
                G=Q**(-m)/(1-m)
            # For c!=0 use (Q**(1-m)-c**(1-m))/((1-m)*(Q-c)).
            assert sy.cancel(sy.diff(x*G,x)-Q**(-m))==0
            planar+=1
    c=sy.Rational(3,5)
    Q=x*y-c*z*z
    for a,r in product(range(4),repeat=2):
        l=a+r+2
        G=-(x*y)**a*sum((-1)**i*sy.binomial(r,i)*(x*y)**(r-i)*Q**(i-l+1)/(i-l+1)
                         for i in range(r+1))/(2*c**(r+1))
        assert sy.cancel(sy.diff(G,z)-(x*y)**a*z**(2*r+1)*Q**(-l))==0
        resonant+=1
    return dict(planar=planar,cone=resonant)


if __name__=="__main__":
    tests=dict(certificate=digest(target),tables=tables(),primitives=primitives(),geometry=degrees())
    store(results/"v20whard_check.json",tests)
    print(tests,flush=True)
