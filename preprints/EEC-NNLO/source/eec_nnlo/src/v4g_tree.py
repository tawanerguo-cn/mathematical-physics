"""Sew the pure-gluon and mixed open quark-line graphs for qqgg at one loop.
Labels zero-based. Momentum vectors give 1,2,3,4,L components."""
from collections import Counter,defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import product,permutations,combinations
from math import prod
from pathlib import Path
from cdrg5_core import three
ROOT=Path(__file__).resolve().parents[1]
E=tuple(tuple(int(i==j) for i in range(5)) for j in range(5))
neg=lambda x:tuple(-i for i in x)
plus=lambda x,y:tuple(i+j for i,j in zip(x,y))
H=-1;A=-2;B=-3;C=-4
pol={2:A,3:B,4:C,5:C}
e0=(0,)*5
V=(*E,neg(E[-1]))
@lru_cache(None)
def K(ids):return tuple(sum(V[i][k] for i in ids) for k in range(5))
def partition(w,arity=None):
    n=len(w)
    for h in ([arity] if arity else range(1,n+1)):
        for c in combinations(range(1,n),h-1):
            yield tuple(w[i:j] for i,j in zip((0,)+c,c+(n,)))
@lru_cache(None)
def gl(word):
    if len(word)==1:return [(1,pol[word[0]],(),())]
    out=[]
    for a,b in partition(word,2):
        for (u,X,f,d),(v,Y,g,e) in product(gl(a),gl(b)):
            for c,Z,h in three(X,K(a),Y,K(b)):
                out.append((u*v*c,Z,f+g+(h,),d+e+(K(word),)))
    for a,b,c in partition(word,3):
        for (u,X,f,d),(v,Y,g,e),(w,Z,h,p) in product(gl(a),gl(b),gl(c)):
            for t,R,r in [(2,Y,(X,Z)),(-1,X,(Y,Z)),(-1,Z,(X,Y))]:
                out.append((u*v*w*t,R,f+g+h+(r,),d+e+p+(K(word),)))
    return out
def insert(parts,blocks):
    c=prod(row[0] for row in blocks)
    v=[row[1] for row in blocks]
    f=sum((row[2] for row in blocks),())
    d=sum((row[3] for row in blocks),())
    for pos in range(len(parts)+1):
        vertices=v[:pos]+[H]+v[pos:]
        w=[vertices[0]];poles=list(d)
        for j in range(1,len(vertices)):
            ids=(0,)+sum(parts[:j],()) if j<=pos else (1,)+sum(parts[j-1:],())
            w.extend((K(ids),vertices[j]))
            poles.append(K(ids))
        yield c*(-1)**(len(parts)-pos),tuple(w),f,tuple(poles)
def born():
    for word in [(2,3),(3,2)]:
        for t in partition(word):
            for blocks in product(*[gl(g) for g in t]):
                for c,w,f,d in insert(t,blocks):
                    yield word,c,w,f,tuple(mask(k[:4]) for k in d)
def mask(x):
    assert min(x)>=0 and max(x)<=1,x
    return sum(v<<i for i,v in enumerate(x))
@lru_cache(None)
def normalize(d):
    """Move loop origin to the photon vertex. External self-energies omitted."""
    shifts=[(0,0,0,0)];ext=[]
    for k in d:
        if k[4]:
            assert abs(k[4])==1
            shifts.append(tuple(v*k[4] for v in k[:4]))
        else:
            m=mask(k[:4])
            if m.bit_count()<=1:return None
            ext.append(m)
    if len(shifts)<2:return None
    offset=tuple(min(q) for q in zip(*shifts))
    loops=tuple(sorted(mask(tuple(a-b for a,b in zip(k,offset))) for k in shifts))
    assert loops[0]==0 and all((a&b)==a for a,b in zip(loops,loops[1:]))
    if loops[-1].bit_count()<2:return None
    return tuple(sorted(ext)),loops,offset
def shift(k,ofs):
    if type(k)==int:return k
    return tuple(x-v*k[-1] for x,v in zip(k,ofs))+(k[-1],)
def sew():
    for word in permutations((2,3,4,5)):
        for t in partition(word):
            if len(t)==1:tag='gluon'
            elif (4,) in t and t.index((4,))<next(i for i,v in enumerate(t) if 5 in v):tag='mixed'
            else:continue
            for blocks in product(*[gl(g) for g in t]):
                for c,w,f,d in insert(t,blocks):
                    rec=normalize(d)
                    if rec is None:continue
                    ext,loops,ofs=rec
                    if tag=='gluon':c=Fraction(c,2*len(loops))
                    yield (tag,tuple(min(i,4) for i in word),c,tuple(shift(k,ofs) for k in w),
                           tuple((shift(a,ofs),shift(b,ofs)) for a,b in f),ext,loops)
def color(a,b):
    """Normalized trace, in units of 1/4."""
    w=a+b[::-1];idx=[(w.index(i),len(w)-1-w[::-1].index(i)) for i in (2,3,4)]
    n=sum((i<k<j<l or k<i<l<j) for (i,j),(k,l) in combinations(idx,2))
    return (4,-2*n,[0,0,1,2][n])
def canonical(k):
    if type(k)==int:return 1,k
    if k==e0:return 0,k
    if k<e0:return -1,neg(k)
    return 1,k

def compressed():
    """Combine pure-gluon monomials differing only by signs or scalar ordering.

    Check explicitly that the gluon loop has commutator color, by testing
    all three color coefficients against both independent Born orderings.
    """
    matrix=defaultdict(Counter)
    for tag,a,c,w,f,e,l in sew():
        if tag!='gluon':
            yield tag,a,c,w,f,e,l
            continue
        chain=[];lines=[]
        for x in w:
            u,y=canonical(x)
            c*=u;chain.append(y)
        for x,y in f:
            u,x=canonical(x)
            v,y=canonical(y)
            c*=u*v;lines.append(tuple(sorted((x,y),key=repr)))
        k=tuple(chain),tuple(sorted(lines,key=repr)),e,l
        for b in [(2,3),(3,2)]:
            for j,z in enumerate(color(a,b)):
                matrix[k][b,j]+=z*c
    for (w,f,e,l),values in matrix.items():
        assert all(not v for (b,j),v in values.items() if j!=2)
        c=values[(2,3),2]
        assert c==-values[(3,2),2]
        if c:yield 'adjoint','FAA',c/2,w,f,e,l

if __name__=='__main__':
    print('tree',len(list(born())))
    print(Counter((t,len(l),len(e)) for t,a,c,w,f,e,l in sew()))
    print(len(set((t,e,l) for t,a,c,w,f,e,l in sew())))
