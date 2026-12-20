"""Replay both the complete n=0 low-weight table and arbitrary selected
one-scale rows using an independent analytic energy integral."""
from v20rfguard import guard
if __name__=='__main__':guard(550)
import json,sys
from collections import defaultdict
import sympy as s
from v20r01_front import read,packed
from v20r01_next import path,coefficient,selected
from v20r01_project import project
from v20r01_reduce import xstage,Pstage,coeff
from v20r01_sum import answer
from v20input import results
import v20rmv_one as old

def replay():
    examples={}
    for g,i,E,N,I,low in selected():
        if g not in (6,7,92,244,701):continue
        Y={tuple(k):(a,d,h,dict(F))for k,a,d,h,F in read(g,0)if k[1]==0}
        X={tuple(k):(a,d,h,{packed(p[:2]+p[3:6]):str(v)for p,v in F.terms()})
            for k,a,d,h,F in coefficient(g,E,N,I,0)}
        assert X==Y,(g,len(X),len(Y))
        examples[g]=len(X)
    D=json.loads((results/'v20r01_sum.json').read_text(encoding='utf8'))['terms']
    V=answer(list(coeff(0)),top=-2)
    assert V==[u for u in D if u[3]<=-2]
    return dict(raw_blocks=examples,low_weight_terms=len(V))

def check(n):
    cases=[g for g,m in old.selected()if m==1]
    used=[v for v in selected()if v[0]in cases]
    D=defaultdict(dict)
    for (c,k,i),v in project(used,n,path(n)).items():D[c,k][i]=v
    V=answer([((c,k,j,i),w)for (c,k),v in D.items()for (j,i),w in Pstage(xstage(v)).items()])
    Q=old.laurent(old.sums(cases,n)[0])
    for c,k,d,h,t in V:
        assert d==0 and k==n
        Q[c,2,k,h]-=s.sympify(t)
    assert not any(v for (c,m,k,h),v in Q.items()if k==n)
    return dict(n=n,cases=cases,nonzero=len(V),mismatches=0)
if __name__=='__main__':
    n=int(sys.argv[1])if len(sys.argv)>1 else 1
    out=dict(n0=replay(),one_scale=check(n))
    (results/f'v20r01_next{n}_check.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
    print(out,flush=True)
