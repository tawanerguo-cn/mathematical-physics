"""Check slope transfers against full partial fractions and raw numerator powers."""
import v20rthree_push as P
from v20rthree_total import predicted
from v20rthree_blocks import bucket
from v20rthree_adj import options,audit
from v20rthree_joint import check as joint_check


def adjacent_check():
    key=147
    raw,_=P.Z.prepare([key])
    polys=P.Z.create_polys(raw[key])
    branches=next(x for cost,x in options(next(iter(polys)))if tuple(x[0]["pair"])==(28,29))
    val={}
    for branch in branches:
        D,S,s,order,fused,stats=P.cached_branch(polys,branch)
        branch["audit"]=audit(D,S,order)
        ans,_=P.Z.F.cautious(D,S,s,order,fused,False,P.fast_step)
        for c,t in ans.items():
            for j,v in t.items():
                val[str(c),str(j)]=val.get((str(c),str(j)),0)+v
    for c,d in P.Z.current(key)["b"].items():
        for j,v in d.items():
            val[c,j]=val.get((c,j),0)-P.Z.sy.sympify(v)
    assert all(P.Z.sy.expand(v)==0 for v in val.values())
    return dict(key=key,paths=branches)


def test_bucket(key):
    matches=P.Z.current(key)["b"]
    raw,_=P.Z.prepare([key])
    polys=P.Z.create_polys(raw[key])
    V=P.cached_branch(polys,P.Z.orbits()[key]["paths"][0])
    def small(*args,**kwargs):
        return bucket(*args,**kwargs,limit=8000)
    ans,prof=P.Z.F.cautious(*V[:5],True,small)
    for c in set(ans)|set(map(int,matches)):
        a=ans.get(c,{})
        b=matches.get(str(c),{})
        for i in set(a)|set(map(int,b)):
            assert P.Z.sy.expand(a.get(i,0)-P.Z.sy.sympify(b.get(str(i),"0")))==0,(c,i)
    return dict(key=key,profile=prof)


def run():
    out=dict(beta=[],cache=[],H=[],predicted=predicted())
    for key in (3,19,147):
        out["beta"].append(P.verify_beta(key))
    out["bucket"]=test_bucket(147)
    out["adjacent"]=adjacent_check()
    joint_check()
    for key,n in ((3,0),(159,1)):
        out["cache"].append(P.check(key,n))
    for key in (19,147,159):
        raw,_=P.Z.prepare([key])
        for ext,L in raw[key].items():
            S=P.Z.create_polys({ext:L if key!=159 else L[:5]})
            for e,sums in S.items():
                H=P.use_H(e,sums,True)
                out["H"].append(dict(key=key,e=e,terms=sum(map(len,sums.values())),
                                     mapped=sum(map(len,H.values()))))
    P.Z.save(P.R.results/"v20rthree_push_check.json",out)


if __name__=="__main__":
    run()
