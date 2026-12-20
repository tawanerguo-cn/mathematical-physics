"""Exact Newton fan of the Gaussian RR Euler kernel."""
from v8trace import rrblocks,edges,root
from flint import fmpq_mpoly_ctx as ctx
from v15kernel import det
from collections import Counter
from itertools import permutations
from functools import lru_cache
import numpy as np, json
def factors(ext,src=True):
    masks=sorted(set(ext))
    X=ctx.get(tuple('x'+str(i) for i in range(3+len(masks)))+tuple('s'+str(i) for i in range(10))*src+('z',))
    g=X.gens()
    r=[*g[:2],X.constant(1)];y=g[2];u=dict(zip(masks,g[3:]))
    z=g[-1]
    W={pair:sum((t for m,t in u.items() if all(m>>i&1 for i in pair)),g[3+len(masks)+j] if src else X.constant(0)) for j,pair in enumerate(edges)}
    def w(i,j):return W[tuple(sorted([i,j]))] if i!=j else 0
    I=range(2,5);a=[w(0,i) for i in I];b=[w(1,i) for i in I]
    P=[[(1+sum(w(i,k)*v for k,v in zip(I,r)) if i==j else 0)-w(i,j)*t for j,t in zip(I,r)] for i in I]
    R=sum(r);D=det(P);T=D*(1+sum(x*v for x,v in zip(a,r)))*(1+sum(x*v for x,v in zip(b,r)))
    V=R*det([row+[x]for row,x in zip(P,a)]+[[-x*v for x,v in zip(b,r)]+[w(0,1)]])
    return [R,1+y,D,(1+y)*T+y*z*(V-T)]
def supp(f):
    return sorted(set(tuple(map(int,e[:-1]))for e,c in f.terms()))
def rays(P):
    import PyNormaliz as nm
    nm.NmzSetNumberOfNormalizThreads(1)
    S=[supp(f) for f in P if len(f)>1]
    n=len(S[0][0]);l=len(S)
    A=[list(e)+[int(j==k)for k in range(l)]for j,L in enumerate(S)for e in L]
    cone=nm.Cone(cone=A)
    assert cone.Rank()==n+l
    return sorted(set(tuple(u[:n])for u in cone.SupportHyperplanes() if any(u[:n])))
def geom(ext):
    P=factors(ext,False)
    V=np.array(rays(P),dtype=int)
    B=np.stack([(V@np.array(supp(f)).T).min(1)for f in P],axis=1)
    base=V@np.array([0,0,1]+[ext.count(e)for e in sorted(set(ext))])+B@np.array([2,1,1,-1])
    slope=V@np.array([1,1,2]+[0]*(V.shape[1]-3))+B@np.array([-3,-4,1,-2])
    return V,B,base+slope,slope
def orbit(E):
    return min(tuple(sorted(sum(1<<p[i] for i in range(5)if a>>i&1)for a in E)) for p in perms)
perms=[p+q for p in permutations(range(2)) for q in permutations(range(2,5))]
def shapes():
    allE=set()
    for src in ('RRg','RRi','RRq','RRs'):
        allE.update(tuple(sorted(E))for _,_,E,_ in rrblocks(src))
    return sorted({orbit(tuple(sorted(sum(1<<p[i]for i in range(5)if a>>i&1)for a in E)))for E in {min(tuple(sorted(sum(1<<p[i]for i in range(5)if a>>i&1)for a in X))for p in permutations(range(5)))for X in allE}for p in permutations(range(5))})
if __name__=='__main__':
    for e in [(5,5,13,13,18,18),(3,3,11,11,20,20),(3,12,18,24,27,30),(6,12,17,17,23,29)]:
        V,B,E,S=geom(e)
        print(e,len(V),Counter(S.tolist()),max(abs(V.ravel())),flush=True)
        if len(V)<25:print(np.c_[V,E,S])
