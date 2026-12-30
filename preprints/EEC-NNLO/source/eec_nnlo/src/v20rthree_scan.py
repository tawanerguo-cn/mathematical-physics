"""Complete RR m=1 x-series ray selection and all-order denominator audit."""
from collections import Counter
import json
import v20a3 as a3
import v20rhard_scan as scan
import v20rhard_fold as fold
from v20input import results, getlines


def selection():
    out={}
    for i,((e,M,V),(L,S)) in enumerate(zip(a3.directions("RR"),
                                            a3.degrees("RR"),strict=True)):
        ids=[j for j,(v,s) in enumerate(zip(V,S)) if v[2]==1 and s==1]
        if 3 not in e:
            continue
        k=e.count(3)
        j,=ids
        w=V[j]
        assert w==[0,0,1,-1]+[0]*(len(w)-4) and L[j]>=3-k
        out[i]=dict(masks=e, reduced=[h for h in e if h!=3], k=k,ray=j,
                    a_min=L[j],s_minus_w=S[j],s=S[j]+w[2])
    return out


def plan(e):
    direct=scan.test(e)
    if direct["kind"]=="MZV":
        return dict(kind="direct",paths=[direct])
    paths=[]
    for knot in fold.knots(e):
        row=fold.scan_one(e,knot)
        assert row["kind"]=="MZV" and row["gauge"]==4 and row["chart"]=="fuse_H"
        paths.append(dict(knots=knot,**row))
    assert paths
    return dict(kind="fold",paths=paths)


def run():
    q=selection()
    done={}
    for i,(e,rows) in enumerate(getlines("RR")):
        if i not in q:
            continue
        row=q[i]
        assert e==row["masks"]
        k=row["k"]
        min01=min(int(t[2][0]) for t in rows)
        assert row["a_min"]==3-k+min01
        row.update(records=len(rows),colors=sorted({t[0] for t in rows}),
                   min01=min01,m0_counts=dict(Counter(t[2][0] for t in rows)))
        reduced=tuple(row["reduced"])
        sig=scan.compressed(reduced)
        if sig not in done:
            done[sig]=plan(reduced)
            if len(done)%12==0:
                scan.cacheclear()
        row.update(done[sig])
        if i==max(q):
            break
    n=dict(groups=len(q),classes=len(done),records=sum(r["records"] for r in q.values()),
           k=dict(Counter(r["k"] for r in q.values())),
           a_min=dict(Counter(r["a_min"] for r in q.values())),
           method=dict(Counter(r["kind"] for r in q.values())),
           folded=[i for i,r in q.items() if r["kind"]=="fold"],
           branches=sum(len(r["paths"]) for r in q.values()),
           gauges=dict(Counter(p["gauge"] for r in q.values() for p in r["paths"])))
    print(n,flush=True)
    out=dict(scope="RR masks containing 3; m=1, w=1, s=2; independent of series order",
             summary=n,rows=q)
    (results/"v20rthree_scan.json").write_text(json.dumps(out,indent=1)+"\n",encoding="utf-8")


if __name__=="__main__":
    run()
