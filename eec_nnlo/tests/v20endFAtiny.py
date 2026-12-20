"""Tiny Dirichlet and beta products with known two-ray periods."""
from v20endFAword import *
from v20endFApoleexact import run as evaluate
from v20jetdbl_stage import gamma_ratio
from v20jetone_exact import mult
from v20stage import add
import sys
def tiny(kind):
    y=ring().gen(1)
    t=ring().gen(4)
    D={}
    p=(t,y,t+y+1)if kind==0 else (t,y,t+1,y+1)
    slopes=(2,3,-8)if kind==0 else (2,3,-6,-8)
    powers=(0,0,-3)if kind==0 else (0,0,-2,-2)
    for x,v in zip(p,slopes):add(D,x,Mat([[v]]))
    keys=tuple(sorted(D))
    C=MZV(8).base
    V=Vertical(0,False,[(None,D,C),(None,{},C)],keys)
    H=Horizontal(V)
    d=[0]*len(keys)
    for x,k in zip(p,powers):d[keys.index(fkey(x))]=k
    R=V.reduce(V.apart(dict(rows=[[0,d,[[[0,0,0],'1']]]])))
    data=[[i,u,[[k,[[list(map(int,m)),str(v)]for m,v in P.terms()]]for k,P in X.items()]] for i,(u,X) in R.items()]
    W=H.reduce(H.apart(H.input(data)))
    idx=700+kind
    (results/f'v20endFAhor_{idx}_0_4.json').write_text(json.dumps(coefs(W)),encoding='utf8')
    table=formwords(idx,0,verbose=False,chart=H)
    vals=evaluate(idx,0)
    from v20mzv import hpl
    Z=MZV(8)
    H0=[0]*9
    for k,i,w,c in table:
        assert set(w)<={0,1}
        H0[k]+=sy.Rational(c)*Z.G(tuple(w))*Z.basis[i]
    if kind==0:
        B=gamma_ratio((2,3,3),(8,),8)
        exp=mult(B,mult([(-8)**i for i in range(9)],[sy.Rational((-4)**i,2)for i in range(9)]))
    else:
        B=gamma_ratio((2,4,3,5),(6,8),8)
        exp=mult(B,mult([(-8)**i for i in range(9)],[(-6)**i for i in range(9)]))
    print('delta',kind,[sy.expand(H0[i]-exp[i-2])for i in range(2,9)])
if __name__=='__main__':
    for j in (0,1):tiny(j)
