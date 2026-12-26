"""Assemble Born-normalized EEC at z^1. Progress entries can be formal."""
import argparse, hashlib
from math import factorial
import sympy as s
from v21rjoin import Rows as PreviousRows, COLORS, weights, clean, res, source
from v20rfringjob import write

NAMES={"v21rhard_C1":"v22r1_C1", "v21rhard_colors":"v22r1_colors",
       "v21rfjoin":"v22r3join", "v21rfjoin_partial":"v22r3join_partial"}


class Rows(PreviousRows):
    def resolve(self,name):
        if name in NAMES and (res/(NAMES[name]+".json")).is_file():
            return NAMES[name]
        if name in ("v21rhard_C1","v21rfjoin"):
            return NAMES[name]
        return name

    def exists(self,name):
        return super().exists(self.resolve(name))

    def get(self,name):
        obj=super().get(self.resolve(name))
        if name=="v21rhard_C1":
            assert obj["complete"] and obj["checked_Q1_poles"]==47 and set(obj["RR_C1"])==set(COLORS)
        if name=="v21rfjoin":
            assert obj["complete"] and not obj["residual"] and set(obj["spectrum_b"])==set(COLORS)
            self.rr3logs=obj["physical_zlog"]
        return obj


def expand_direct(raw,c):
    """Multiply each measured cut by exp(m b L), no pole substitutions."""
    q={}
    for (color,k,j),v in source(1).items():
        if color==c and v:
            assert -7<=k<=0 and 0<=j<=7+k,(color,k,j)
            q[k,j]=v
    for cut in ("RV","RR"):
        for m in (1,2,3):
            for p,v in raw.parts[cut,m,c].items():
                if not v:
                    continue
                for j in range(1-p):
                    k=p+j
                    q[k,j]=q.get((k,j),s.S.Zero)+v*s.Rational(m**j,factorial(j))
    logs=[]
    for k in range(-7,1):
        for j in range(8+k):
            v=s.expand(q.get((k,j),s.S.Zero))
            if k==0 and j<=2:
                logs.append(v)
            else:
                assert not v,("non-cancelling singularity",c,k,j,v)
    return logs


def calculate(partial=False):
    if not __debug__:
        raise RuntimeError("do not disable validation assertions")
    raw=Rows().load(partial)
    d={c:raw.cell(c) for c in COLORS}
    checked=[]
    old=raw.get("v21rjoin_partial")["coefficients"]
    old_entries=new_entries=0
    for c,row in d.items():
        if not row["missing"]:
            assert not row["unverified_equations"] and row["single_log_routes"]==2,c
            assert expand_direct(raw,c)==list(map(clean,row["log"])),c
            checked.append(c)
        if hasattr(raw,"rr3logs"):
            assert clean(raw.rr3logs[c]["single_log"])==clean(row["log"][1]),c
        for v,y in zip(row["log"],old[c]["log"],strict=True):
            if y is not None:
                assert clean(v)==clean(y),("v21",c,v,y)
                old_entries+=1
            elif v is not None:
                new_entries+=1
    full=len(checked)==len(COLORS)
    if not partial:
        assert full,"incomplete real cuts"
    summed=[s.expand(sum(w*s.sympify(d[c]["affine"][j]) for c,w in zip(COLORS,weights,strict=True)))
            for j in range(3)]
    assert summed[2]==clean(raw.log2["nf5"]["log2"])
    if full:
        assert all(not v.free_symbols for v in summed) and old_entries+new_entries==21
    d["nf5"]=dict(log=[str(x) if not x.free_symbols else None for x in summed],
                   affine=list(map(str,summed)),
                   numeric=[str(s.N(x,40)) if not x.free_symbols else None for x in summed])
    for name in ("v20vseries_exact.json.gz","v20vseries_uv32.json.gz"):
        raw.hashes[name]=hashlib.sha256((res/name).read_bytes()).hexdigest()
    return dict(n=1,N=2,complete=full,colors=list(COLORS),weights=list(map(str,weights)),
        scope="Born dSigma/dz at a^3, mu=Q, b=-epsilon. z^1 times log=[1,log z,log^2 z]. "
              "Coefficients in the full table are direct VV+UV and six real cut sums. "
              "Only progress tables can have unresolved formal entries.",
        checked_colors=checked,direct_zero_pole_slots=28*len(checked),
        direct_zero_high_log_slots=5*len(checked),old_entries=old_entries,
        new_entries=new_entries,sha256=raw.hashes,coefficients=d)


if __name__=="__main__":
    from v20rfseven_guard import install
    install(505)
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--progress",action="store_true")
    args=parser.parse_args()
    result=calculate(args.progress)
    for c,t in result["coefficients"].items():
        print(c,t.get("missing",[]),t["numeric"],flush=True)
    print("directly checked",result["checked_colors"],"new physical slots",result["new_entries"])
    write(res/("v22rjoin_partial.json" if args.progress else "v22rjoin.json"),result)
