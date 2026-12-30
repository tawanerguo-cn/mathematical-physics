"""Direct independent 01 and 23 relative vectors, with both radial tilts."""
from functools import lru_cache
from itertools import product,permutations
from collections import defaultdict
from flint import fmpq_series as Rat,fmpq_mat as Mat
from v20star import rise,ang,ring,fkey,Set,plus
from v20jetsch import gamma
from v20rfour import degree
@lru_cache(None)
def tensor(D,n):
    lines=[ang[i]for i,k in enumerate(D)for _ in range(k)]
    k=-D[4];d=n-3-sum(D);h=Rat([1,1])
    assert k in (1,2)
    g=defaultdict(Rat)
    # A centre, B=01, C=23. Vectors in each distance A+c_B B+c_C C.
    # Entries are integer powers of x,y,r,s,Z=x+y,V=r+s,P=Z+V.
    for perm in permutations(range(len(lines))):
        rest=set(perm);cycles=0
        while rest:
            i=next(iter(rest));cycles+=1
            while i in rest:rest.remove(i);i=perm[i]
        for t in product(range(3),repeat=len(lines)):
            m=t.count(1);q=t.count(2);a=len(t)-m-q
            sign=1
            row=[-m,-m,-q,-q,-a-m,-a-q,a]
            for i,j in enumerate(perm):
                for l in (i,j):
                    r,s=lines[l]
                    if t[i]==1:
                        row[1-r]+=1
                        if r:sign=-sign
                    elif t[i]==2:
                        row[5-s]+=1
                        if s==2:sign=-sign
            w=h**cycles*rise(Rat([1+d,-2]),m)*rise(h-k,q)/rise(h,m)/rise(h,q)
            g[tuple(row)]+=w*sign
    return {e:w for e,w in g.items()if w}
def build(key,data):
    I,p,J=key
    assert p==(4,)
    n=len(I)
    x,y,r,s,u=ring().gens()[:5]
    X=(x,y,r,s);Z=x+y;V=r+s;P=Z+V;E=P+y*u;H=1+u
    F=(*X,Z,V,P,E,H,u)
    ext=[sum(X[i]for i in range(4)if j>>i&1)+(u*y if j&2 else 0)for j in J]
    D={fkey(t):Mat([[v]])for t,v in zip(F,(4,4,1,1,-3,0,1,-8,2,0))}
    for f in ext:D.setdefault(fkey(f),Mat(1,1))
    K=Set(D)
    axes=[K.lookup[fkey(t)]for t in F]
    pref=K.product([(t,-1)for t in ext])[1]
    T=defaultdict(Rat)
    for j,w,g,v,idx in data:
        k=-g[4];a=n-sum(g);d=a-3
        C=Rat(gamma(a).coeffs())*Rat([0]*j+[v])
        if k==2:C/=Rat([-1,1])
        B=(w[0]+1-d,w[1]+1-d,w[2]+k,w[3]+k,d,-k,1-n,-5+degree(I,J,w),3-n+w[1])
        base=list(pref)
        for m,r0 in zip(axes,B):base[m]+=r0
        for t,z in tensor(g,n).items():
            e=base[:]
            for m,r0 in zip(axes,t):e[m]+=r0
            T[tuple(e)]+=C*z
    return D,{k:w for k,w in T.items()if w}

