"""Minimal rays of a common normal cone in the nonnegative orthant.

Double description in small dimension, followed by pulling triangulation.
All arithmetic, including chart Jacobians, is integral.
"""
from math import gcd
from itertools import combinations
from functools import cache
from v4toric import determinant

def clip(R,forms):
    """R stores ray -> all active inequalities as an integer bit mask."""
    for mask,h in forms:
        vals={r:sum(i*j for i,j in zip(r,h))for r in R}
        if min(vals.values())>=0:continue
        if max(vals.values())<=0:return {}
        pos=[r for r,v in vals.items()if v>0]
        neg=[r for r,v in vals.items()if v<0]
        nxt={r:(m|mask if vals[r]==0 else m)for r,m in R.items()if vals[r]>=0}
        dim=len(h)
        for p in pos:
            for q in neg:
                f=R[p]&R[q]
                if f.bit_count()<dim-2:continue
                if any((m&f)==f for r,m in R.items()if r!=p and r!=q):continue
                v=tuple(vals[p]*x-vals[q]*y for x,y in zip(q,p))
                d=gcd(*v);r=tuple(i//d for i in v)
                nxt[r]=f|mask
        R=nxt
    return R
def triangulate(R):
    rays=tuple(sorted(R));n=len(rays);d=len(rays[0]);facets={}
    for i,r in enumerate(rays):
        b=R[r]
        while b:
            f=b&-b;b^=f
            facets[f]=facets.get(f,0)|(1<<i)
    fac=tuple(sorted(set(facets.values())))
    def descend(bits,k):
        if bits.bit_count()==k:
            yield tuple(rays[i]for i in range(n)if bits>>i&1)
            return
        faces={f&bits for f in fac if f&bits!=bits and (f&bits).bit_count()>=k-1}
        faces=[f for f in faces if not any(f!=g and f&g==f for g in faces)]
        apex=max((j for j in range(n)if bits>>j&1),key=lambda j:sum((f>>j&1)for f in faces))
        for f in sorted(faces):
            if f>>apex&1:continue
            for simplex in descend(f,k-1):yield (rays[apex],*simplex)
    yield from descend((1<<n)-1,d)
@cache
def tight(dim,supp):
    R={tuple(int(i==j)for j in range(dim)):((1<<dim)-1)^(1<<i)for i in range(dim)}
    def project(R,offset):
        if offset==len(supp):
            for T in triangulate(R):
                d=determinant(T)
                assert d>0
                yield T,d
            return
        S=supp[offset]
        for i,a in enumerate(S):
            forms=[]
            for j,b in enumerate(S):
                if j==i:continue
                h=tuple(y-x for x,y in zip(a,b))
                forms.append((1<<(dim+sum(map(len,supp[:offset]))+j),h))
            child=clip(R,forms)
            if child:yield from project(child,offset+1)
    return tuple(project(R,0))
