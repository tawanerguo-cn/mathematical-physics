"""CDR tree four-parton cut. Labelled s12,s13,s14,s23,s24,s34. Q^2=1.
Relative to a^2 dPi4, fixed Born divisor 4, with gg symmetry factor.
In D dimensions multiply by (exp(gamma_E*eps)*Gamma(1-eps)/Gamma(2-2eps))^2/(1-eps).
raw(S,D,J) returns ggFF,ggFA,4q_direct,4q_exchange where the last
multiplies CF(CF-CA/2); numeric and poly combine as FF, FA, Ff.
J=None is the physical (untruncated) rational tree.
"""
from itertools import product,combinations
from math import prod
from functools import lru_cache
from collections import defaultdict
import json
from phase_mom3 import F,ctx,ROOT
from cdrg5_core import insert,gl,trace,K

C=ctx(4)
pairs=list(combinations(range(4),2))
k,l=(K((i,)) for i in (2,3))
H=-1
tags=('ggFF','ggFAcov','ggFAghost','direct','exchange12_14')
def channel(X):
    return list(insert(((2,3),),((1,X,(),(12,)),)))
def ordered(i,j):
    return list(insert(((i,),(j,)),(gl((i,))[0],gl((j,))[0])))+[
       term for x in gl((i,j)) for term in insert(((i,j),),(x,))]
def exchange():
    # Seam: p1 V12 p2 gamma_b p3 gamma_a p4 bar(V14).
    # Build the reversed second half by hand. X and Y are Lorentz indices.
    X=-2;Y=-3
    partner=[(1,(Y,K((0,1,2)),H),(),(6,7)),(-1,(H,K((1,2,3)),Y),(),(6,14))]
    for a,(s,w,f,d) in product(channel(X),partner):
        yield a,(s,w+(l,X,k,Y),f,d)
def diagrams():
    # Sign factors include the polarization metric on the photon.
    # trace returns 2^4 times a trace divided by 4.
    M=ordered(2,3);N=ordered(3,2)
    for a,b in product(M+N,repeat=2):yield 0,-1,a,b
    for a,b in product(M,N):yield 1,1,a,b
    # ghost and antighost on the cut, opposite ghost assignments
    for a,b in product(channel(k),channel(l)):yield 2,-2,a,b
    # Tr[P3 gamma_a P4 gamma_b] = 4(k_a l_b + l_a k_b - k.l g_ab)
    for x,y in [(k,l),(l,k)]:
        for a,b in product(channel(x),channel(y)):yield 3,-8,a,b
    for a,(s,w,f,d) in product(channel(-2),repeat=2):
        yield 3,8,a,(s,w,f+((k,l),),d)
    # Anchor one of the four equal-after-integration interferences
    for a,b in exchange():yield 4,4,a,b
@lru_cache(None)
def rows():
    data=defaultdict(lambda:C.constant(0))
    # Fifth external momentum is absent. Reuse the Clifford contraction engine.
    m=tuple(C.gens()[pairs.index(e)] if e in pairs else C.constant(0)
            for e in combinations(range(5),2))
    for tag,c,a,b in diagrams():
        for n,P,d in trace(a,b):
            assert P.total_degree()==3 and len(d)==4 and all(0<r<15 for r in d)
            data[tag,d,n]+=c*P.compose(*m)
    return [(i,d,n,v/128) for (i,d,n),v in sorted(data.items()) if v]
def at(S,D=4,J=None):
    """Unsymmetrized exchange representative here only; rational S or floats."""
    if J is not None and (type(J)!=int or J<1):raise ValueError('J must be a positive integer or None')
    if len(S)!=6:raise ValueError('s12,s13,s14,s23,s24,s34')
    poly=hasattr(S[0],'compose')
    if poly and J is None:raise ValueError('untruncated kernel is rational')
    exact=poly or all(isinstance(x,(int,F)) for x in S)
    S=tuple(S if poly or not exact else map(F,S))
    G={}
    for m in (3,5,6,7,9,10,11,12,13,14):
        t=sum(v for (i,j),v in zip(pairs,S) if m>>i&1 and m>>j&1)
        G[m]=1/t if J is None else sum((1-t)**r for r in range(J))
    out=[0]*5
    for i,d,n,P in rows():
        if poly:v=P.compose(*S)
        elif exact:v=P(*S)
        else:v=sum((int(c.p)/int(c.q))*prod(x**int(r) for x,r in zip(S,m) if r) for m,c in P.terms())
        out[i]+=v*D**n*prod(G[m] for m in d)
    return tuple(out)
def relabel(S,p):
    return tuple(S[pairs.index(tuple(sorted((p[i],p[j]))))] for i,j in pairs)
def raw(S,D=4,J=None):
    F4,A4,gh,d,x=at(S,D,J)
    # sum the four interferences divided by 2!2!: C, V and C V
    c=(1,0,3,2);v=(2,3,0,1);w=(3,2,1,0)
    t=(x+sum(at(relabel(S,g),D,J)[-1] for g in (c,v,w)))/4
    return F4,A4+gh,d,t
def numeric(S,D=4,J=None):
    b,a,d,x=raw(S,D,J)
    return b+x,a-x/2,d
def poly(D,J=1):
    return numeric(C.gens(),F(D),J)
def uv(B):
    """Coefficient of a^3/eps, before the D-dimensional phase and Born factors."""
    u,v,w=B
    return 0*u,-11*u/3,-11*v/3,4*u/3,(4*v-11*w)/3,4*w/3

def archive():
    obj=dict(order=[str(x) for x in C.gens()],channels=tags,
             note='Rows [channel index, D power, four denominator masks, [[numerator exponents, integer],...]]. Divide by 128. Mask bit j=0..3 denotes p_(j+1). Exchange anchor only, see derivations/v4b.md.',
             rows=[])
    for tag,d,n,P in rows():
        terms=[]
        for h,v in (128*P).terms():
            assert v.q==1
            terms.append([tuple(map(int,h)),int(v.p)])
        obj['rows'].append([tag,n,d,terms])
    return obj
if __name__=='__main__':
    obj=archive()
    (ROOT/'data/v4b_tree.json').write_text(json.dumps(obj,separators=(',',':'))+'\n')
    print(len(obj['rows']),[len(q) for q in poly(4)])
