"""Exact support counts and reusable-template timings, with no extrapolated timings."""
from collections import Counter
from itertools import product
from time import monotonic
from math import prod
from pathlib import Path
import json
import v20rthree_fast as F

E,R=F.E,F.R


def base(e):
    g=E.ring().gens()
    r={2:g[0],3:g[1],4:E.ring().constant(1)}
    u=dict(zip(sorted(set(e)),g[2:]))
    R0=sum(r.values())
    def w(i,j):
        if i==j:
            return 0
        return sum(t for k,t in u.items() if k>>i&1 and k>>j&1)
    A,B=[R0+sum(r[i]*w(a,i) for i in r) for a in [0,1]]
    D=sum(r[i]*prod(1+w(i,j) for j in r if i!=j) for i in r)
    M=[[(R0+sum(r[k]*w(i,k) for k in r) if i==j else -r[j]*w(i,j))for j in r]for i in r]
    V=E.det([p+[w(0,i)] for p,i in zip(M,r)]+[[-r[j]*w(1,j) for j in r]+[w(0,1)]])
    return A,B,D,R0,V


def counts():
    tab={}
    for i,r in R.plans().items():
        a,b,d,r0,v=base(r['reduced'])
        orig=len(v)
        rem=[]
        for tag,f in zip("ABDR",[a,b,d,r0]):
            if v and not v%f:
                rem.append(tag)
                v=v//f
        tab[i]=dict(removed=rem,unreduced=orig,reduced=len(v),reduced_square=len(v*v),
                    degrees=list(map(int,v.degrees()))[:len(set(r['reduced']))+2])
    totals={}
    for tag in ("unreduced","reduced","reduced_square"):
        seq=sorted(x[tag] for x in tab.values())
        totals[tag]=dict(sum=sum(seq),min=seq[0],max=seq[-1],middle=seq[len(seq)//2])
    totals["reduced_groups"]=sum(bool(x["removed"]) for x in tab.values())
    totals["single_term_groups"]=sum(x["reduced"]==1 for x in tab.values())
    totals["zero_groups"]=sum(x["reduced"]==0 for x in tab.values())
    return dict(scope="support of V0 prior to source contraction or multiplication by polynomials",
                totals=totals,rows=tab)


def samples():
    saved=[]
    for i,e,rows in E.data([3,26]):
        c=3 if i==3 else 0
        begin=monotonic()
        t=F.Template(e,rows,c)
        prep_time=monotonic()-begin
        assert base(t.e)[-1]==F.jets(t.e,t.gauge)[3][E.ZERO]
        obj=dict(i=i,col=c,template_keys=len(t.table),reduced_support=len(t.v0),
                 preparation_seconds=prep_time,rows=[])
        for n in range(5 if i==3 else 3):
            begin=monotonic()
            row=R.evaluate(i,e,rows,n,c,template=t)
            row["seconds"]=monotonic()-begin
            print(i,n,row["source_monomials"],round(row["seconds"],3),row["b"],flush=True)
            if n<=1 or (n==2 and i==3):
                begin=monotonic()
                raw=R.evaluate(i,e,rows,n,c)
                E.checkeq(raw,row)
                row["direct_comparison"]=dict(seconds=monotonic()-begin,
                    source_monomials=raw["source_monomials"],equal=True)
            obj["rows"].append(row)
        saved.append(obj)
    return saved


if __name__=="__main__":
    p=counts()
    print(p["totals"],flush=True)
    p["samples"]=samples()
    (R.results/"v20rthree_cost.json").write_text(json.dumps(p,indent=1)+"\n",encoding="utf-8")
