"""Compare packed support arithmetic with the existing root-by-root lift."""
from v20rfseven_fast import fast,generic
from v20rfseven import calc
from v20treecalc import vectors,Stage,mzv,Set

def check(name,c):
    t=next(calc(name,0,c))
    c,nums,D,E,var,V,a=t
    order=V[0][1]
    n=len(order)+1
    C=mzv(n)
    start=C.base;A=vectors(E,n)
    count=0
    for i,j in enumerate(order):
        if len(order)-i<=3:break
        L=Stage(D,order[i:])
        k=Set(D).lookup.get(L.x0)
        drop=k is None or all(u[k]>=0 for u in A)
        D,start=L.advance(start,C,drop)
        U=generic(A,L)
        Z=fast(A,L)
        assert U==Z
        count+=len(U)
        A=Z
    print(name,count,flush=True)

if __name__=='__main__':
    check('e0_j5',2)
    check('e12_j7',0)

