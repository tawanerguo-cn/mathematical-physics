"""Check the last rational reducer independently on the full 320-coordinate example."""
import v20jetdbl_general as gen
from v20jetdbl_general_quad import *

def check():
    key=((13,15),(2,),(6,14))
    order=(4,1,9,3,0)
    T=Star(*key);H,E=T.lean(T.expression(0))
    A=vectors(E,7);Z=mzv(7);C=Z.base
    for i,j in enumerate(order[:-1]):
        L=Stage(H,order[i:])
        k=Set(H).lookup.get(L.x0)
        drop=k is None or all(u[k]>=0 for u in A)
        H,C=L.advance(C,Z,drop)
        A=forward(A,L,False)
    j=order[-1]
    print('polys',[str(poly(f,j))for f in sorted(H)],C.nrows(),len(A),flush=True)
    a=integrate(H,A,C,Z,j,True)
    data=json.loads((results/'v20jetdbl_general_jr.json').read_text(encoding='utf8'))
    diff=[sy.expand(v-sy.sympify(u)) for u,v in zip(data['raw'],a,strict=True)]
    print('difference',diff,flush=True)
    assert not any(diff)

if __name__=='__main__':check()
