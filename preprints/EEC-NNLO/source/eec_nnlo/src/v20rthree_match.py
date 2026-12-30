"""Mellin slope audit and assembly of the RR m=1 leading small-z residue."""
import json
from collections import Counter
import sympy as s
import v20a3 as a3
import v20rthree as R
from v20rthree_run import aggregate


def read(name):
    return json.loads((R.results/("v20rthree_"+name+".json")).read_text(encoding="utf8"))


def geometry():
    fan=a3.directions("RR")
    bounds=a3.degrees("RR")
    cells=R.plans()
    cost=read("cost")
    all_positive=Counter()
    for (e,_,V),(L,S) in zip(fan,bounds,strict=True):
        for v,l,q in zip(V,L,S,strict=True):
            w=v[2]
            if w>0 and w==q:
                assert w==1 and ((3 in e and l in (1,2)) or (3 not in e and l==3))
                all_positive[3 in e,l]+=1
    slope=Counter()
    zero={}
    for idx,info in cells.items():
        i=int(idx)
        e,_,V=fan[i]
        L,S=bounds[i]
        assert e==info["masks"]
        for j,(v,l,q) in enumerate(zip(V,L,S)):
            w=v[2]
            if q!=w:
                continue
            slope[w,q,l]+=1
            if w:
                assert j==info["ray"] and w==1
            else:
                assert l>0
        if cost["rows"][idx]["reduced"]==0:
            assert all(not (m&2) for m in e if m!=3)
            zero[i]={}
    for i,e,rows in R.E.data(zero):
        C=Counter(sum(int(m[j]) for j in (0,4,5,6)) for c,t,m,p,q in rows)
        assert max(C)==2
        zero[i]=dict(sorted(C.items()))
    return dict(all_RR_m1=[[flag,l,n] for (flag,l),n in sorted(all_positive.items())],
                transverse_zero_slope=[[w,k,l,q] for (w,k,l),q in sorted(slope.items())],
                vanishing_after_n2=zero)


def load_table(name):
    f=read(name)
    assert f["complete"] and f["b_through"]==0 and f["processed"]==len(f["groups"])
    keys=[int(i) for i,r in R.plans().items() if r["k"]+f["x_power"]>=0]
    assert keys==f["groups"]==[v["i"] for v in f["entries"]]
    vals=[]
    for row in f["entries"]:
        records=row["values"]
        r=R.plans()[str(row["i"])]
        assert sorted(v["c"] for v in records)==r["colors"]
        assert sum(v["records"] for v in records)==r["records"]
        assert all(v["x_power"]==f["x_power"] and v["k"]==r["k"] for v in records)
        for v in records:
            assert not any(x["bad"] for x in v["branches"])
        vals.extend(records)
    direct=aggregate(vals)
    assert direct==f["total"]
    return direct,dict(groups=f["processed"],group_colors=len(vals),
                       traces=sum(v["records"] for v in vals),nonempty=sum(bool(v["b"]) for v in vals),
                       keys=sum(t["keys"] for v in vals for t in v["branches"]),
                       rays=sum(t["rays"] for v in vals for t in v["branches"]))


def scale(n):
    """G_3 times B(2+2b,3+4b); Euler constants cancel exactly."""
    b=s.Symbol("b")
    q=(1+2*b)*(2+2*b)*(1+2*b)
    p=2*(1+b)*s.prod(i+6*b for i in range(1,5))
    z=[s.S.One]
    for j in range(1,n+1):
        z.append(sum((-1)**k*(2*2**k-1-6**k)*s.zeta(k)*z[j-k]
                     for k in range(2,j+1))/s.Integer(j))
    # Never expand log gamma with floating-point coefficients.
    r=s.series(q/p,b,0,n+1).removeO().expand()
    return [s.expand(sum(r.coeff(b,j)*z[k-j] for j in range(k+1))) for k in range(n+1)]


def run():
    base=geometry()
    m2,t2=load_table("m2")
    m1,t1=load_table("m1")
    assert not any(m2.values())
    n=max(-int(i) for d in m1.values() for i in d)
    f=scale(n)
    out={}
    for c,t in m1.items():
        d={int(j):s.sympify(q) for j,q in t.items()}
        out[c]={str(k):str(s.expand(sum(f[k-j]*y for j,y in d.items() if j<=k)))
                for k in range(-n,1)}
    # A fourfold unresolved pole of the reduced four-leg tree can only leave
    # the two primary legs hard. Their g -> 0 weighted-energy loss vanishes.
    from ibp_insertions import antenna_qq,N,F,C,e
    fac=s.cancel(antenna_qq()[-1]/(N-1/N)).expand().coeff(e,-4)
    inclusive=s.expand(2*F*fac.xreplace({1/N:C-2*F,N:C}))
    y=s.Symbol('y')
    predicted=s.expand(inclusive*F*s.integrate(y*(1+y*y),(y,0,1)))
    assert predicted==s.Rational(3,2)*F**3+s.Rational(3,8)*F**2*C
    assert n==4 and all(s.sympify(t["-4"])=={"FFF":s.Rational(3,2),"FFA":s.Rational(3,8)}.get(c,0)
                        for c,t in out.items())
    result=dict(**base,scope="RR only, m=1, coefficient of z^(-1+b), Born normalization dz, b=-epsilon",
                audits={"x^-2":t2,"x^-1":t1},q_m2=m2,q_m1=m1,
                scale_b0_up=list(map(str,f)),RR_A1=out,leading_pole_check=str(predicted))
    (R.results/"v20rthree_match.json").write_text(json.dumps(result,indent=1)+"\n",encoding="utf-8")
    print(result)


if __name__=="__main__":
    run()
