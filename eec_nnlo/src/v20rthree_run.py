"""Accumulate all selected input rows at a common x power, single threaded."""
import argparse
import gc
import json
import time
from collections import Counter
import sympy as sy
import v20rthree as r
import v20rhard_scan as scan


def aggregate(saved):
    S={}
    for row in saved:
        t=S.setdefault(row['color'],Counter())
        for n,x in row['b'].items():
            t[int(n)]+=sy.sympify(x)
    return {k:{str(i):str(sy.expand(v)) for i,v in sorted(tab.items()) if sy.expand(v)}
            for k,tab in sorted(S.items())}


def run(power,ids=None,top=0,name=None):
    source=r.plans()
    ids=sorted([int(i) for i,x in source.items()
                if power+x['k']>=0 and (ids is None or int(i) in ids)])
    path=r.results/('v20rthree_'+(name or str(power).replace('-','m'))+'.json')
    head=dict(scope="RR mask 3, m=1 positive ray; no G3, x^eta or (1+x)^(-J)",
              x_power=power,b_through=top,groups=ids)
    table={}
    if path.exists():
        old=json.loads(path.read_text(encoding='utf-8'))
        assert all(old[k]==v for k,v in head.items())
        if old["complete"]:
            print(old["total"],flush=True)
            return
        table={row['i']:row for row in old["entries"]}
    start=time.monotonic()
    for i,e,rows in r.E.data([i for i in ids if i not in table]):
        n=e.count(3)+power
        values=[]
        for col in sorted({q[0] for q in rows}):
            values.append(r.evaluate(i,e,rows,n,col,top))
        table[i]=dict(i=i,values=values)
        summary=dict(**head,processed=len(table),complete=len(table)==len(ids),
                     entries=[table[j] for j in sorted(table)])
        if summary['complete']:
            summary["total"]=aggregate([u for rec in summary["entries"] for u in rec["values"]])
        path.write_text(json.dumps(summary,indent=1)+'\n',encoding='utf-8')
        if len(table)%4==0 or summary['complete']:
            print(len(table),i,round(time.monotonic()-start,2),flush=True)
            scan.cacheclear()
            gc.collect()
    if len(table)==len(ids):
        print(json.loads(path.read_text(encoding='utf-8'))["total"],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('power',type=int)
    p.add_argument('--top',type=int,default=0)
    p.add_argument('--ids',nargs='+',type=int)
    p.add_argument('--name')
    a=p.parse_args()
    run(a.power,a.ids,a.top,a.name)
