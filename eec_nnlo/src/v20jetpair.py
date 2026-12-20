"""No internal higher propagator, K3q;4 tree. Pair and chain angular bubbles."""
from v20jet4 import series
from flint import fmpq as Q,fmpq_poly as Poly
from collections import defaultdict,Counter
from functools import lru_cache

chain=(-1,0,0,-1,-1)
double=(-1,-1,-1,-1,0)

def classify(D):
    D=tuple(D)
    # D indices are 02,03,12,13,23.
    if D==double:return 4,Q(1)
    if D==double[:-1]+(1,):return 4,Q(-1,2)
    if D==chain:return 3,Q(1)
    if D in [(-1,0,1,-1,-1),(-1,1,0,-1,-1)]:return 3,Q(1,3)
    # If some integrated point sees at most one pole the loop is scaleless.
    assert (sum(D[i]<0 for i in (0,2,4))<=1 or sum(D[i]<0 for i in (1,3,4))<=1)
    return 0,Q(0)

def read():
    records=Counter();tab=defaultdict(Poly);graphs=Counter()
    for I,J,P in series():
        if I:continue
        for c,k,X,D,p,q in P:
            typ,z=classify(D)
            records[tuple(J),typ]+=1
            graphs[tuple(D),typ]+=1
            if typ:
                T=tuple(i+2+int(j<2) for j,i in enumerate(X))
                assert min(T)>=0
                tab[tuple(J),typ,T,c]+=Poly([0]*k+[z*Q(p,q)])
    assert len({J for J,r in records})==25 and sum(records.values())==1152
    return {k:v for k,v in tab.items()if v},records,graphs

def add(*args,shift=0):
    a,b=zip(*args)
    return (sum(a)+shift,sum(b))
@lru_cache(None)
def split(J,T):
    """Return beta prefactors, exponents at 0,1, and Euler kernels (p_i,q_i)."""
    t=[(v,2) for v in T]
    if J==(5,13):
        a,b,c,d=t
        return ((a,c),(add(a,c,shift=-1),d),(add(a,c,d,shift=-2),b)),None,None,()
    if J==(5,12,14):
        a,b,c,d=t
        return (),add(b,d),c,((add(b,c,d,shift=-2),a),(b,d))
    X,Y=J
    def part(m):
        s=[t[i]for i in range(4)if (m>>i)&1]
        if len(s)==2:fac.append(tuple(s))
        assert len(s)<=2
        return add(*s) if s else None
    fac=[]
    a,b,c,d=part(X&~Y),part(Y&~X),part(X&Y),part(15^ (X|Y))
    if a[0]<1:a,b=b,a
    if d:fac.append((add(a,b,c,shift=-2),d))
    assert len(fac)==1
    p=add(b,c,shift=-1)
    return tuple(fac),b,c,((p,a),)

if __name__=='__main__':
    T,recs,D=read()
    print(len(T),D)
    print(Counter({t:sum(v for (J,j),v in recs.items() if j==t) for t in (0,3,4)}))
    for J,i,X,c in T:
        f,u,v,g=split(J,X)
        for a,b in f:assert min(a[0],b[0])>=0
        if g:
            assert v[0]>=1 and u[0]>=0,(J,X,g,u,v)
            for p,q in g:assert p[0]>=0 and q[0]>=1
    print(len({split(J,X)for J,i,X,c in T}))
