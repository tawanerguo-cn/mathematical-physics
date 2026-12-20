"""Insert S14/S14 in a completed S13^2 sector, then use the positive ray chart."""
import json
import sympy as sy
from v20rfthirteen_mv import evaluate,cases,results
from v20rfthirteen_split import division
def verify():
    x,y=sy.symbols('x y')
    for m in (1,2,3):
        for n in (1,2,3):
            z=sum(c*(x if K[0]==6 else y)**(-len(K))*(y-x)**(-l)
                  for K,i,l,c in division((6,)*m+(14,)*n))
            assert sy.cancel(z-x**(-m)*y**(-n))==0
    table=json.loads((results/'v20rfthirteen_rows.json').read_text('utf8'))
    (I,p,J),data=next(z for i,z in enumerate(cases())if i==210)
    c=4
    assert p==(1,3)and J==(13,13)
    entries=[]
    for j,X,D,w,idx in data[c]:
        for h in (1,2,3):
            shift=tuple(a+int(i==h)for i,a in enumerate(X))
            entries.append((j,shift,D,w,idx))
    A=evaluate((I,p,J+(14,)),{c:entries})
    B=table['210']['b'][str(c)]
    assert all(not sy.expand(sy.sympify(A.get(k,'0'))-sy.sympify(B.get(k,'0')))for k in A.keys()|B.keys()),(A,B)
    print('S14/S14 exact, 57 original records, 171 inserted records',A)
if __name__=='__main__':verify()
