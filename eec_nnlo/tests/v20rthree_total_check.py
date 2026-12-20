"""Check all frozen inputs and the angular convolution via an independent
Cauchy projection of the original Gamma/Beta functions in complex b.
"""
from hashlib import sha256
from pathlib import Path
import json
import mpmath as mp
import sympy as sy

root=Path(__file__).resolve().parents[1]/"results"


def read(name,digest=None):
    data=(root/name).read_bytes()
    if digest:
        assert sha256(data).hexdigest()==digest
    return json.loads(data)


def number(text):
    return mp.mpf(str(sy.N(sy.sympify(text),95)))


def test():
    out=read("v20rthree_B1.json")
    data={p:read(p,h)for p,h in out["inputs"].items()}
    old=data["v20rthree_match.json"]
    U=data["v20rthree_zero.json"]
    H=data["v20rhard_all.json"]
    batches=[read(t["file"],t["sha256"])for t in U["batches"]]
    ids=[m["i"]for t in batches for m in t["members"]]
    assert sorted(ids)==list(range(166)) and len(batches)==69
    assert len(ids)+H["groups"]==out["groups"]==630
    assert sum(out["input_records"].values())==1128099
    assert sum(out["used_records_x0"].values())==838290
    assert not any(old["q_m2"].values())and old["q_m1"]==out["q_m1"]
    assert out["coherent_check"] and [out["RR_B1"][c]["-4"]for c in out["colors"]]==["9/5","9/20","1/8","0","0","0","0"]
    for j,c in enumerate(out["colors"]):
        rows=[t["b"].get(str(j),{})for t in [*batches,H]]
        powers=set().union(*(t.keys()for t in rows),out["q0"][c])
        for k in powers:
            total=sum(sy.sympify(t.get(k,"0"))for t in rows)
            assert not sy.expand(total-sy.sympify(out["q0"][c].get(k,"0"))),(c,k)
    n=96
    with mp.workdps(84):
        pts=[]
        for j in range(n):
            b=mp.exp(2*mp.pi*mp.j*j/n)/32
            eta,J=3+2*b,3+4*b
            g=mp.exp(-3*mp.euler*b)*mp.gamma(eta)/(2*(1+b)*mp.gamma(1+b)*mp.gamma(J))
            f0=g*mp.beta(eta,J)
            f1=g*((eta-1-b)*mp.beta(eta-1,J)-J*mp.beta(eta,J))
            pts.append((b,f0,f1))
        checks={}
        for c in out["colors"]:
            q0,q1=[[(int(k),number(x))for k,x in out[w].get(c,{}).items()]for w in ("q0","q_m1")]
            vals=[(b,f0*sum(x*b**k for k,x in q0)+f1*sum(x*b**k for k,x in q1))for b,f0,f1 in pts]
            for k in range(-4,1):
                projection=mp.fsum(y*b**(-k)for b,y in vals)/n
                target=number(out["RR_B1"][c][str(k)])
                delta=abs(projection-target)
                assert delta<mp.mpf("1e-66"),(c,k,delta)
                checks[c,k]=delta
        err=max(checks.values())
        report=dict(sha256=sha256((root/"v20rthree_B1.json").read_bytes()).hexdigest(),
                    exact_batches=len(batches),groups=out["groups"],colours=out["colors"],
                    contour=dict(nodes=n,radius="1/32",dps=mp.mp.dps,coefficients=len(checks),
                                 max_abs_error=mp.nstr(err,8),
                                 by_colour={c:mp.nstr(max(z for (x,k),z in checks.items()if x==c),8)for c in out["colors"]}))
    (root/"v20rthree_total_check.json").write_text(json.dumps(report,separators=(",",":"))+"\n",encoding="utf8")
    print(report,flush=True)


if __name__=="__main__":
    test()
