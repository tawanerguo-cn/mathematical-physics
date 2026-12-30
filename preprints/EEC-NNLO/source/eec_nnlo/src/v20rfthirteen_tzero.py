"""Transfer an outer 02 edge to zero. The transfer fraction is a true beta integral."""
from collections import defaultdict
from functools import lru_cache
from math import comb,factorial
from itertools import product
from v20rfthirteen_mv import evaluate,beam,sy,zero,clean,plus,valdict
from v20rfthirteen_tri import b,h,one
from v20rfthirteen import degree
from v20rfbeam_core import angular as kernel
from v20star import pairings

@lru_cache(None)
def factors(i,j):
    term=beam.term
    A=beam.plus(term(1,0),term(-1,1),term(1,2,4),term(-1,2,3))
    B=beam.plus(term(1,1,4),term(-1,1),term(1,0,3),term(-1,2,3))
    F=[(A,term())]*i+[(B,term(1,3))]*j
    assert len(F)<=4
    arr=[]
    for pairs,singles in pairings(tuple(range(i+j))):
        dots=[]
        for k,l in pairs:
            count=int(k>=i)+int(l>=i)
            dots.append(term(2,3)if count==2 else term(2)if not count else beam.plus(term(),term(1,3),term(-1,4)))
        for bits in product((0,1),repeat=len(singles)):
            arr.append((len(pairs),sum(bits),beam.times(*dots,*(F[v][k]for k,v in zip(bits,singles)))))
    return arr
@lru_cache(None)
def beta(x,n):
    assert x>=-2,(x,n)
    return factorial(n)/beam.rising(3+x+2*b,n+1)
def reflect(X,D):
    return (*X[:2],X[3],X[2]),(D[1],D[0],D[3],D[2],D[4])
def solve(key,data,show=True):
    I,p,J=key
    assert I in ((13,15),(13,15,15)) and p in ((0,1),(1,2),(0,1,2),(0,1,3))
    rev=6 in J
    if rev:assert set(J)=={6}
    else:assert p in ((0,1),(0,1,3))and set(J)<={5,7,13}
    T=defaultdict(zero);R=defaultdict(list)
    for c,G in data.items():
        for k,X,D,w,idx in G:
            if rev:X,D=reflect(X,D)
            d,a,i,f,j=D
            assert d==-1 and min(a,f)==-1
            x,y,r,s=X
            H=5-degree(I,J,X)
            g=r+1-i-j
            assert g>=0
            for u in range(i+1):
                for z in range(j+1):
                    if not u+z:continue
                    coef=(-1)**(u+z+1)*comb(i,u)*comb(j,z)
                    Y,E=X,(u+z-1,a,i-u,f,j-z)
                    if rev:Y,E=reflect(Y,E)
                    R[c].append((k,Y,E,w*coef,idx))
            for l,t,V in factors(i,j):
                pref=w*b**(k+1)*beam.rising(1-b,len(I)-l-1)/h
                for q in range(g+1):
                    m=t+q
                    tag=(c,3+y-len(I),7+x+y+s-len(I)+m,r-l-m,-J.count(13),-J.count(5),H)
                    for (dx,dy,ds,dd,de,dk),z in V.items():
                        T[tag,(x+3+m+dx,y+2+dy,s+1+ds,0,0,0),dd+a,de+f,len(I)-l-dk]+=z*pref*comb(g,q)*beta(x,m)
    Y=defaultdict(zero)
    for (tag,ex,d,e,k),v in clean(T).items():
        for (l,vec),z in kernel(d,e,k):Y[tag,l,plus(ex,vec)]+=z*v
    target=(I,((0,)if p==(0,1)else(2,))if rev else (1,),J)
    if len(p)==3:target=(I,(0,2)if rev else (1,3),J)
    V=evaluate(target,{},show,clean(Y))
    if not R:return V
    W=evaluate(target,R,show)
    return valdict({int(j):sy.expand(sy.sympify(V.get(j,'0'))+sy.sympify(W.get(j,'0')))for j in V.keys()|W.keys()})
