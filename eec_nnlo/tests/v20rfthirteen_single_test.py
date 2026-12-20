"""One angular denominator in the new chart versus Gaussian leaf elimination."""
from v20rfthirteen_mv import evaluate,cases,results
from v20rfthirteen_tri import W
import json,sys
import sympy as sy

def verify(ids):
    table=json.loads((results/'v20rfthirteen_rows.json').read_text('utf8'))
    for i,(key,data) in enumerate(cases()):
        if i not in ids:continue
        I,p,J=key
        c=min(data,key=lambda j:len(data[j]))if i!=208 else 0
        G=data[c]
        for m in ((6,7)if i==208 else (0,)):
            L=G if not m else [(j,tuple(xi+int(k==h)for k,xi in enumerate(X)),D,w,idx)
                               for j,X,D,w,idx in G for h in range(4)if m>>h&1]
            k=(I,p,tuple(sorted(J+(m,))))if m else key
            print('begin positive',i,c,k,flush=True)
            A=evaluate(k,{c:L})
            B=table[str(i)]['b'][str(c)]
            for t in A.keys()|B.keys():
                diff=sy.expand(sy.sympify(A.get(t,'0'))-sy.sympify(B.get(t,'0')))
                assert not diff,(i,c,m,t,diff)
            print('single confirmed',i,c,m,len(G),len(L),flush=True)
if __name__=='__main__':verify(list(map(int,sys.argv[1:]))or [18,96,208,221])
