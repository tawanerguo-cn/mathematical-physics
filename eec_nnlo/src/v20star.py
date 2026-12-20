"""Polynomial elimination of two leaves at fixed Gaussian precision transfer.
Instead of differentiating a conditional covariance at fixed L, a radial
source changes the transfer coordinate. This removes spurious x_i poles.
"""
from v20tree import *
from itertools import product
def rise(z,n):
    return prod((z+i for i in range(n)),start=Rat([1]))
def pairings(L):
    if not L:
        yield (),()
        return
    for pairs,unpaired in pairings(L[1:]):yield pairs,(L[0],)+unpaired
    for j in range(1,len(L)):
        for pairs,unpaired in pairings(L[1:j]+L[j+1:]):
            yield ((L[0],L[j]),)+pairs,unpaired

class Star(Geometry):
    def __init__(self,I,p,J,sector=0):
        super().__init__(I,p,J,sector)
        self.ctr={k:i for j,k,i in self.walk}
        self.leaves=([3,2]if self.ctr.get(2)==3 else [2,3])
        self.rmoment=lru_cache(None)(self._rmoment)
        self.condition=lru_cache(None)(self._condition)
    def _rmoment(self,edges,d):
        # Dot products of the two remaining Gaussian vectors.
        P=self.P
        z=self.z;Z=self.Z
        h=Rat([1,1]);e=Rat([1+d,-2])
        T=[P([(z[1],1),(Z,-1)]),P([(z[0],1),(Z,-1)],-1)]
        g=P([(Z,-1)])
        m=P([(Z,1),(z[0],-1),(z[1],-1)])
        res=self.o
        for kinds in product(range(3),repeat=len(edges)):
            n=kinds.count(1)
            if n%2:continue
            a,b,c=kinds.count(0),n//2,kinds.count(2)
            V=P()*(rise(Rat([Q(1,2)]),b)*rise(h,a+b)*rise(e,b+c)/rise(h,b))
            for k,(i,j)in zip(kinds,edges):
                if k==1:V=V*(T[i]+T[j])
                if k==2:V=V*T[i]*T[j]
            for j in range(a+b):V=V*g
            for j in range(c+b):V=V*m
            res=res+V
        return res
    def _condition(self,edges,step,k2,k3,d):
        if step<2:return self.rmoment(edges,d)
        i=self.leaves[step-2]
        k=k2 if i==2 else k3
        a=edges.count((i,i))
        jl=tuple((x+y-i) for x,y in edges if (x==i)^(y==i))
        rest=tuple(v for v in edges if i not in v)
        m=self.ctr.get(i,0)
        res=self.o
        for pairs,single in pairings(jl):
            j=len(pairs)
            for l in range(a+1):
                shift=len(single)+l
                if shift and not k:continue
                w=comb(a,l)*rise(Rat([1-k+j,1]),a-l)/2**j
                C=self.P([(self.w[i] if k else self.z[i],j),(self.z[i],-a-len(jl)),
                          (self.L[i],shift)])*w
                t=rest+pairs+tuple((r,m)for r in single)+((m,m),)*l
                g=tuple(sorted(tuple(sorted(v))for v in t))
                res=res+C*self.condition(g,step-1,k2,k3,d)
        return res
    def _angular(self,D,d):
        self.forms()
        k={i:-D[j]for j,i,r in self.walk}
        k2=k.get(2,0);k3=k.get(3,0)
        E=[ang[i]for i,a in enumerate(D)for _ in range(a)]
        out=self.o
        for terms in product(range(3),repeat=len(E)):
            e=[]
            for t,(i,j)in zip(terms,E):
                e.append(((i,i),(i,j),(j,j))[t])
            V=self.condition(tuple(sorted(e)),3,k2,k3,d)
            out=out+V*((-2)**terms.count(1))
        return out.v
