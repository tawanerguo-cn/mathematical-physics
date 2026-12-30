"""Per-geometry Gamma checks and a fixed-cost high-order series sample."""
from time import monotonic
import json

from v20rthree_gamma import Gamma,SUPPORTED,E,R


def run():
    out=[]
    for i,e,rows in E.data(SUPPORTED):
        cols=sorted({q[0]for q in rows})
        col=min(cols,key=lambda j:sum(u[0]==j for u in rows))
        if i in (3,20):
            col=3
        t=monotonic()
        gamma=Gamma(i,e,rows,col)
        row=dict(i=i,e=e,c=col,compile_seconds=monotonic()-t,samples=[])
        p=[0,1,2,4,9,17,32] if i==3 else ([0,1] if i==20 else [0])
        for n in p:
            t=monotonic()
            v=gamma.solve(n)
            v["seconds"]=monotonic()-t
            if n<=1:
                a=R.evaluate(i,e,rows,n,col)
                E.checkeq(a,v)
                v["checked_against_transport"]=True
            row["samples"].append(v)
            print(i,n,col,v["monomials"],v["gamma_products"],round(v["seconds"],3),v["b"],flush=True)
        out.append(row)
    path=R.results/"v20rthree_gamma.json"
    path.write_text(json.dumps(out,indent=1)+"\n",encoding="utf-8")


if __name__=="__main__":
    run()
