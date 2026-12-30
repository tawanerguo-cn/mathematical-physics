"""Check a single D13 denominator against the independent Jacobi/Wick method."""
from v20jtri_cross import candidate
from v20jtri import cases,results,s,json,Q
from v20jetF13 import ctx
from v20jetF13_red import first,systems,reduce_once
from v20jetF13_simplify import collect
import v20jetF13_shared as G

def direct(source):
    ctx.cap=12
    A=first(source)
    B=collect(reduce_once(1,systems()[1],A),3)
    C=reduce_once(2,systems()[2],B)
    assert all(v.prec>=8 and not v[0]and not v[1]for v in C.values())
    R=G.transport13(G.periods(6))
    vals=[G.O]*7
    for (key,i,K),v in C.items():
        j,k=divmod(i,128)
        for a in range(2,8):
            for l in range(8-a):
                vals[a+l-1]+=R[j][l][k]*v[a]
    pref=G.mul(G.gamma_ratio((-2,),(1,)),[8*(-1)**j for j in range(7)])
    return G.mul([G.decode(v)for v in vals],pref)

def run():
    key=((13,15,15),(3,),())
    rows=cases(4)[key]
    assert len(rows)==28
    def source():
        for j,X,D,v,idx in rows:yield (3,()),0,j,X,D,v
    a=direct(source)
    print('Jacobi',a,flush=True)
    ctx.cap=12
    r=candidate({key:rows})[126]
    diff=[s.expand(x-y)for x,y in zip(a,r)]
    print('difference',diff,flush=True)
    assert not any(diff)
    out=dict(scope='FAf I=(13,15,15), p=(3,), J=(), independent single-edge cross-check only.',records=len(rows),b=a,difference=diff)
    (results/'v20jtri_single.json').write_text(json.dumps(out,default=str,indent=1)+'\n',encoding='utf8')

if __name__=='__main__':run()
