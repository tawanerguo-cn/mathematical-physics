"""Assemble all 166 mask-3 x^0 coefficients and optionally the whole RR m=1 z^b."""
from collections import Counter,defaultdict
from hashlib import sha256
import json,sys
import sympy as sy
import v20rthree_zero as Z
from v20rthree_match import scale

R,E=Z.R,Z.E


def digest(p):
    return sha256(p.read_bytes()).hexdigest()


def audit_geometry():
    """All b-blind rays are ordinary positive single mass axes."""
    rows=[]
    for key,d in sorted(Z.orbits().items()):
        e=tuple(t for t in next(iter(d["members"].values()))[0] if t!=3)
        for branch in d["paths"]:
            knot=tuple(branch.get("knots",()))
            obj=R.K.Folded(e,knot) if knot else E.Ordinary(e)
            rays=E.audit(obj.D,[(0,)*len(obj.D)],obj.active,False)
            axes=[]
            for v,n,m in rays:
                if n:
                    continue
                assert v[0]==v[1]==0 and sum(v)==1 and min(v)>=0,(key,v)
                assert not (knot and obj.fused and v[-1]),(key,v)
                axes.append(v.index(1))
            rows.append(dict(key=key,knots=knot,rays=len(rays),mass_axes=sorted(axes)))
    result=dict(rays=sum(t["rays"]for t in rows),branches=len(rows),
                zero_slope=sum(len(t["mass_axes"])for t in rows),entries=rows)
    Z.save(R.results/"v20rthree_zero_axes.json",result)
    return result


def add_tables(*tables):
    H=defaultdict(Counter)
    for table in tables:
        for c,row in table.items():
            for i,v in row.items():
                H[c][int(i)]+=sy.sympify(v)
    return {c:{str(i):str(sy.expand(v))for i,v in sorted(H[c].items()) if sy.expand(v)}
            for c in sorted(R.colors)}


def collect():
    from v20rthree_adj import plan_paths
    plans=R.plans()
    covered=set()
    orbs=Z.orbits()
    stats=[]
    total=[]
    accepted=Counter()
    elapsed=0
    shared=set()
    for key,plan in sorted(orbs.items()):
        obj=Z.current(key)
        assert obj is not None and obj["complete"],key
        assert "partial" not in obj
        assert obj["key"]==key and obj["seed"]==plan["seed"]
        assert [t["i"]for t in obj["members"]]==sorted(plan["members"])
        for m in obj["members"]:
            i=m["i"]
            assert i not in covered
            covered.add(i)
            base=plans[str(i)]
            assert m["masks"]==base["masks"] and m["records"]==base["records"]
            assert Z.O.permute(m["masks"],m["p"])==plan["members"][i][0]
            assert sum(m["used"].values())==sum(x for j,x in base["m0_counts"].items() if int(j)<=base["k"])
            accepted.update(m["used"])
        branches=plan_paths(key,obj)
        assert len(obj["branches"])==len(branches)
        if "shared" in obj:
            from v20rthree_shared import group
            assert tuple(obj["shared"])==group and key in group
            shared.add(key)
            if key==58:
                from v20rthree_shared import plans as shared_plans
                from v20rthree_chart import normalize
                D0=None
                for i,branch in shared_plans().items():
                    e=tuple(x for x in orbs[i]["members"][i][0]if x!=3)
                    D,_,order,meta=normalize(i,branch,e,{})
                    assert D0 is None or D==D0
                    D0=D
                    assert order==(4,2,5,3,0,1)
                ref=json.loads(json.dumps(shared_plans()))
                for leaf in obj["branches"][0]["isolated"]:
                    assert [s["key"]for s in leaf["stats"]]==list(group)
                    assert all(s["branch"]==ref[str(s["key"])]for s in leaf["stats"])
        if any(t.get("relations")for t in obj["branches"]):
            from v20rthree_isolate import dependencies
            if key==58 and "shared" in obj:
                from v20rthree_shared import source
                _,_,joint=source()
                relations=dependencies(joint)
            else:
                raw,_=Z.prepare([key])
                relations=dependencies(raw[key])
            for col,d in relations.items():
                check=Counter()
                for c,r in d.items():
                    for j,v in obj["b"].get(str(c),{}).items():
                        check[j]+=sy.Rational(str(r))*sy.sympify(v)
                for j,v in obj["b"].get(str(col),{}).items():
                    check[j]-=sy.sympify(v)
                assert not any(sy.expand(x)for x in check.values())
        for t,p in zip(obj["branches"],branches,strict=True):
            for col,d in t.get("relations",{}).items():
                assert {str(c):str(v)for c,v in relations[int(col)].items()}==d
            assert tuple(t.get("pair",()))==tuple(p.get("pair",())) and t.get("endpoint")==p.get("endpoint")
            chosen=Z.choose_order(key,p)
            if t.get("decoupled"):
                assert key==23
                chosen=tuple(i for i in chosen if i!=4)
            if t.get("chart"):
                from v20rthree_chart import normalize
                e=tuple(i for i in next(iter(plan["members"].values()))[0] if i!=3)
                _,_,chosen,meta=normalize(key,p,e,{})
                assert t["chart"]==meta["chart"] and t["roots"]==meta["roots"]
            if t.get("isolated"):
                from v20rthree_isolate import interval
                inputs=defaultdict(list)
                for term in t["isolated"]:
                    inputs[term["col"]].append(term)
                    if "tail"in term:
                        tail=term["tail"]
                        slices=tail["intervals"]
                        assert key==58 and term["col"]==1 and tail["axes"]==3
                        assert slices[0][0]==0 and slices[-1][1]==tail["total"]
                        assert all(a[1]==b[0]for a,b in zip(slices,slices[1:]))
                        assert all(0<=a<b for a,b in slices)
                for color,leaves in inputs.items():
                    n,={r["total"]for r in leaves}
                    if any("split_at" in r for r in leaves):
                        assert key==58 and {r["split_at"]for r in leaves}in({2},{3})
                        assert len({r["source_total"]for r in leaves})==1
                        assert len({r["basis_sha256"]for r in leaves})==1
                    if any("nested"in r for r in leaves):
                        assert key==58 and color==1
                        X=[r for r in leaves if r["node"].startswith("r0")]
                        count,={r["nested"]["total"]for r in X}
                        assert len({r["nested"]["digest"]for r in X})==1
                        for r in X:
                            m=r["nested"]
                            assert m["root"]=="r0"and m["axes"]==3
                            assert tuple(m["span"])==interval("r"+r["node"][2:],count)
                        pairs=sorted(r["nested"]["span"]for r in X)
                        assert pairs[0][0]==0 and pairs[-1][1]==count
                        assert all(a[1]==b[0]for a,b in zip(pairs,pairs[1:]))
                    limits=sorted(interval(r["node"],n)for r in leaves)
                    assert limits[0][0]==0 and limits[-1][1]==n
                    assert all(a[1]==b[0]for a,b in zip(limits,limits[1:]))
            assert tuple(t["order"]) in (tuple(p["order"]),chosen) and t["knots"]==p.get("knots",[])
        total.append({R.colors[int(c)]:row for c,row in obj["b"].items()})
        prof=[item for t in obj["branches"]for item in t["profile"]]
        stats.append(dict(key=key,members=sorted(plan["members"]),file=Z.path(key).name,
                          sha256=digest(Z.path(key)),branches=len(obj["branches"]),
                          maxrank=max((v[2]for v in prof),default=0),
                          maxkeys=max((v[3]for v in prof),default=0)))
        elapsed+=obj["seconds"]
    assert covered==set(range(166)) and len(stats)==69
    assert not shared or shared=={58,131,159}
    input_counts=Counter()
    used=Counter()
    for i,e,data in E.data(covered):
        k=e.count(3)
        input_counts.update(str(c)for c,j,m,p,q in data)
        used.update(str(c)for c,j,m,p,q in data if int(m[0])<=k)
    assert sum(input_counts.values())==301896 and used==accepted and sum(used.values())==286423
    out=dict(scope="RR mask 3, m=1, coefficient of x^0 in Q, b=-epsilon. No G3 or explicit angular factors.",
             groups=len(covered),complete=True,orbits=len(stats),seconds=round(elapsed,3),
             colors=list(R.colors),input_records=dict(input_counts),used_records=dict(used),
             source_sha256=digest(R.results/"v20_RR.jsonl.gz"),
             q0_mask3=add_tables(*total),batches=stats)
    if shared:
        out["shared_branch"]={"owner":58,"included":["58 full","131 endpoint 13","159 knots (13,23)"],
                              "remaining":["131 endpoint 12","159 first three knots"]}
    return out


def combine(q0,q1):
    """Contribution to z^b from the m=1 x^0 and x^-1 coefficients."""
    b=sy.Symbol("b")
    n=max(0,*(-int(i) for t in (q0,q1) for L in t.values() for i in L))
    f=scale(n)
    c=(2+2*b)/(5+6*b)
    g=(2+b)-(3+4*b)*c
    pol=sum(f[j]*b**j for j in range(n+1))
    weights=[sy.series(r*pol,b,0,n+1).removeO().expand() for r in (c,g)]
    values={}
    for col in sorted(R.colors):
        row=Counter()
        for table,w in zip((q0,q1),weights,strict=True):
            for i,v in table.get(col,{}).items():
                for k in range(int(i),1):
                    row[k]+=w.coeff(b,k-int(i))*sy.sympify(v)
        values[col]={str(i):str(sy.expand(row[i]))for i in range(-n,1)}
    factors=[[str(w.coeff(b,i))for i in range(n+1)]for w in weights]
    return values,factors


def predicted():
    """Highest-pole check from two coherent legs and the LO angular density."""
    from ibp_insertions import antenna_qq,antenna_gg,N,F,C,e
    z,y=sy.symbols("z y")
    a=(1-y)/(1-z*y)
    q=2-y-a
    w=(a*y)**2/(1-z*y)
    qg=sy.cancel(w*(y*y+q*q)/((1-y)*(1-q)))
    qq=sy.cancel(w*(y*y+a*a)/((1-y)*(1-a))/2)
    I=sy.integrate(sy.cancel(sy.cancel(z*qg).diff(z).subs(z,0)),(y,0,1))
    J=sy.integrate(sy.cancel(qq.subs(z,0)),(y,0,1))
    quark=sy.cancel(antenna_qq()[-1]/(N-1/N)).expand().coeff(e,-4)
    quark=sy.expand(2*F*quark.xreplace({1/N:C-2*F,N:C}))
    gluon=antenna_gg()[-1].expand().coeff(e,-4).subs(N,C)
    assert I==sy.Rational(9,10) and J==sy.Rational(1,20)
    expr=(I*F*quark+J*F*gluon).expand()
    return {c:str(expr.coeff(F,j).coeff(C,3-j)) for c,j in (("FFF",3),("FFA",2),("FAA",1))}


def run(mask_only=False):
    obj=collect()
    outpath=R.results/"v20rthree_zero.json"
    Z.save(outpath,obj)
    print("mask 3",obj["q0_mask3"],flush=True)
    if mask_only:
        return
    match=R.results/"v20rthree_match.json"
    hard=R.results/"v20rhard_all.json"
    early=json.loads(match.read_bytes())
    ordinary=json.loads(hard.read_bytes())
    assert not any(early["q_m2"].values())
    assert ordinary["groups"]==464 and ordinary["colors"]==obj["colors"]
    extra={R.colors[int(c)]:row for c,row in ordinary["b"].items()}
    q=add_tables(obj["q0_mask3"],extra)
    b1,factors=combine(q,early["q_m1"])
    pred=predicted()
    check=all(sy.sympify(b1[c].get("-4","0"))==sy.sympify(pred.get(c,"0")) for c in b1)
    check=check and all(sy.sympify(v)==0 for rows in b1.values()for j,v in rows.items() if int(j)<-4)
    dec={c:{k:str(sy.N(sy.sympify(v),45))for k,v in row.items()}for c,row in b1.items()}
    counts=Counter(obj["input_records"])+Counter(ordinary["input_records"])
    accepted=Counter(obj["used_records"])+Counter(ordinary["m01_zero_records"])
    assert sum(counts.values())==1128099 and sum(accepted.values())==838290
    out=dict(scope="RR only, m=1, coefficient of z^b, Born normalization dz, b=-epsilon.",
             groups=630,inputs={p.name:digest(p)for p in (outpath,hard,match)},
             colors=list(R.colors),input_records=dict(counts),used_records_x0=dict(accepted),
             q0=q,q_m1=early["q_m1"],weight_q0=factors[0],weight_q_m1=factors[1],
             RR_B1=b1,decimal=dec,coherent_prediction=pred,coherent_check=check)
    print("RR_B1",b1,"highest pole",pred,check,flush=True)
    Z.save(R.results/"v20rthree_B1.json",out)


if __name__=="__main__":
    if "--axes" in sys.argv:
        print({k:v for k,v in audit_geometry().items() if k!="entries"})
    else:
        run("--mask-only" in sys.argv)
