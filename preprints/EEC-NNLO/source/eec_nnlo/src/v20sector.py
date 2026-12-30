"""Exact pulling triangulation of common Newton fans and a counting audit.
Every mask is a set of extreme rays. No floating point rank decisions.
"""
from functools import lru_cache
import numpy as np
from v16geom import supp

def bits(i):
    while i:
        b=i&-i
        yield b.bit_length()-1
        i-=b

def full(S,d):
    """All inclusion maximal sets, discarding sets too small to have rank d."""
    L=[]
    for t in sorted((x for x in set(S) if x.bit_count()>=d),key=lambda i:(-i.bit_count(),i)):
        if not any(u&t==t for u in L):L.append(t)
    return tuple(L)

class Pull:
    def __init__(self,V,P):
        n=V.shape[1]
        # A mask for every exposed monomial of each separate polynomial.
        cuts=[];inputs=[]
        for p in P:
            E=np.array(supp(p),dtype=np.int64)
            L=V@E.T
            A=L==L.min(1)[:,None]
            m=[sum(1<<int(i)for i in np.flatnonzero(c))for c in A.T]
            inputs.append(m)
            cuts.append(full(m,n))
        # Keep all masks (also at low dimension) for the boundary recursion.
        self.tests=tuple(sorted({x for m in inputs for x in m if x}))
        start=((1<<len(V))-1,)
        for q in sorted(cuts,key=len):
            start=full((a&b for a in start for b in q),n)
            if not start:raise ArithmeticError('incomplete fan or support')
        self.maximal=tuple(sorted(start))
        self.n=n
        self.masks=inputs
        self.mesh=lru_cache(None)(self._facets)
        self.size=lru_cache(None)(self._count)
    def _facets(self,m,d):
        pivot=m&-m
        T=full((m&x for x in self.tests if not x&pivot),d-1)
        assert T
        return T
    def _count(self,m,d):
        if m.bit_count()==d:return 1
        return sum(self.size(v,d-1)for v in self.mesh(m,d))
    def _generate(self,m,d):
        if m.bit_count()==d:
            yield tuple(bits(m));return
        p=(m&-m).bit_length()-1
        for f in self.mesh(m,d):
            for child in self._generate(f,d-1):
                yield (p,)+child
    def __len__(self):return sum(self.size(m,self.n) for m in self.maximal)
    def cones(self):
        for m in self.maximal:yield from self._generate(m,self.n)
    def generators(self):
        """One common minimum per polynomial per full cone."""
        for m in self.maximal:
            indices=[]
            for L in self.masks:
                idx,=[i for i,t in enumerate(L)if m&t==m]
                indices.append(idx)
            yield indices
    def matrix(self):return np.array(list(self.cones()),dtype=np.int64)
def subdiv(V,P):
    return Pull(V,P).matrix()
