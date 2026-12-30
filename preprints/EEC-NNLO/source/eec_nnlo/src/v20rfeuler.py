"""N=1 energy Euler identity on the turned 034 triangle, b=-epsilon."""
from collections import defaultdict
from flint import fmpq as Q,fmpq_poly as Poly
from v20rfour import degree,ang
from v20rfguard import guard

ids=(164,172,200)

def partition(I,J,U):
    """Turned I, J, rows. Return all three-edge and tree rows through b^9."""
    I=tuple(I);J=tuple(J)
    assert I in ((13,15),(15,)) and J in ((5,),(10,))
    sgn=1 if J==(5,)else -1
    marked=ang[0]if sgn==1 else ang[3]
    B=defaultdict(Poly)
    for j,X,D,q,i in U:
        assert D[0]==D[3]==D[4]==-1 and D[1]>=0 and D[2]>=0
        B[tuple(X),tuple(D),i]+=Poly([0]*j+[q])
    out=defaultdict(list)
    for (X,D,idx),P in B.items():
        if not P:continue
        a=5+sum(X[i]for i in marked)-len(I)-len(J)
        assert a,(I,J,X,D)
        v=Q(0);t=[]
        for j in range(10):
            v=(P[j]-4*v)/a
            t.append(v)
        def put(A,e,K,x,d,w):
            for j,c in enumerate(w.coeffs()[:10]):
                if c:out[A,e,K].append((j,x,d,c,idx))
        W=Poly(t)
        put(I,(0,3,4),(),X,D,W*Poly([5-degree(I,J,X),8]))
        for m in I:
            for e in ((0,) if m==13 else (0,3)):
                x=tuple(k+int(l in ang[e])for l,k in enumerate(X))
                d=tuple(k+int(l==e)for l,k in enumerate(D))
                p=tuple(l for l in (0,3,4)if l!=e)
                put(tuple(sorted(I+(m,))),p,J,x,d,W*(sgn if e==0 else -sgn))
    return dict(out)

def source(idx,c):
    from v20rfring import select,turn
    I,p,J,U=select(idx,c)
    return turn((I,p,J),U)

def records():
    from v20rfcycles import data
    return sorted((U[0][-1],c)for (I,p,J,c),U in data().items() if U[0][-1]in ids and len(p)==3)

