"""Complete list of simultaneous soft and angular rates in the hard-pair frame."""
from v16group import *
import numpy as np
from itertools import combinations
def compatible(a,b):return a&b in (0,a,b)
def charts():
    for L in combinations([m for m in range(3,31)if m.bit_count()>=2 and m&3!=3],3):
        if all(compatible(i,j)for i,j in combinations(L,2)):yield L
def generate(L):
    import PyNormaliz as nm
    nm.NmzSetNumberOfNormalizThreads(1)
    X=np.array([[int(k==i or k==j)for k in range(2,5)]+[int(m>>i&m>>j&1)for m in L]for i,j in edges])
    B=[X[[i for i,(a,b)in enumerate(edges)if m>>a&m>>b&1]].tolist()for m in range(3,31)if m.bit_count()>2 and m&3!=3]
    A=[v+[int(j==i) for j in range(len(B))]for i,g in enumerate(B)for v in g]+np.eye(6+len(B),dtype=int).tolist()[:6]
    P=nm.Cone(cone=A)
    for u in P.SupportHyperplanes():
        if any(u[:6]):yield tuple([0,0]+u[:3]),tuple((X@u[:6]).tolist())
@lru_cache(None)
def orbit(e,x):
    return min((tuple(e[i]for i in p),tuple(x[edges.index(tuple(sorted((p[i],p[j]))))] for i,j in edges))for p in permutations(range(5)))
def directions():
    return sorted({orbit(e,x)for L in charts()for e,x in generate(L)})
def profile(r):
    e,x=r
    return e,tuple(x[k]-e[i]-e[j]for k,(i,j)in enumerate(edges))
if __name__=='__main__':
    R=directions();print(len(list(charts())),len(R))
    for j,r in enumerate(R):print(j,*profile(r))
