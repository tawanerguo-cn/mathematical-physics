"""Exact checks for the sparse pole recurrence and the filtered Euler paths."""
import json
import v20jseven as j
from v20treecalc import Stage,mzv,vectors,Set,forward,ctx
from v20jthirteen_fast import fast
from v20jseven_last import Mat,path,euler
from v20jseven_terminal import validate
from v20jseven_forward import validate as validate_general
def run():
    ctx.cap=14
    assert validate()
    assert validate_general()
    d=j.domain();cases=[]
    for k,c in [(((7,15),(2,),(3,)),2),(((7,15),(2,4),()),0)]:
        D,E,P,a=j.setup(k,c,d[k][c])
        o=P[0][1];N=len(o)+2
        T=Stage(D,o);z=Set(D).lookup.get(T.x0)
        Z=mzv(N)
        T.advance(Z.base,Z,z is None or all(u[z]>=0 for u in E))
        A=vectors(E,N)
        left=forward(A,T)
        right=fast(A,T)
        assert left==right
        cases.append(dict(key=k,c=c,source=len(E),output=len(left)))
    # Dense probe ensures all periods of the small alphabet are exercised.
    checked=[]
    for N in (3,5,6):
        E=euler(N)
        F=Mat([[i+2*j+1 for i in range(E.r)]for j in range(3)])
        M={i:Mat([[i+j+1,k,i*i+j]for j,k in enumerate([1,3,4])])for i in [-1,0,1]}
        for rev in (False,True):
            assert path(N,F,M,rev)==E.path(F,M,rev)
            checked.append(dict(weight=N,reverse=rev,dimension=E.r))
    result=dict(rays=cases,signed_last=checked,terminal_pole_recurrence=dict(checked=5,exact=True),
                moving_pole_recurrence=dict(checked=5,exact=True))
    print(result)
    (j.results/'v20jseven_operators.json').write_text(json.dumps(result,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':run()
