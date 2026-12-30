"""Feynman-gauge ordered trees, full (not transversality reduced) vertices."""
from itertools import permutations,product,combinations
from collections import Counter,defaultdict
from functools import lru_cache
from math import prod
from pathlib import Path
from phase_mom3 import ctx,F
from abel5 import pair
ROOT=Path(__file__).resolve().parents[1]
orders=list(permutations((2,3,4)))
pairs=list(combinations(range(5),2))
photon=-1
def external(j):return -j
@lru_cache(None)
def K(ids):return tuple(int(i in ids) for i in range(5))
@lru_cache(None)
def massmask(ids):return sum(1<<i for i in ids)
def scalar(x,a,y,b):return tuple(a*u+b*v for u,v in zip(x,y))
def three(X,x,Y,y):
    # each term (sign, Lorentz vector, contracted scalar product)
    yield -1,scalar(x,1,y,-1),(X,Y)
    yield -1,Y,(scalar(x,1,y,2),X)
    yield 1,X,(scalar(x,2,y,1),Y)
@lru_cache(None)
def gl(word):
    if len(word)==1:return [(1,external(word[0]),(),())]
    out=[]
    for r in range(1,len(word)):
        a,b=word[:r],word[r:]
        for (u,X,f,d),(v,Y,g,e) in product(gl(a),gl(b)):
            for c,V,h in three(X,K(a),Y,K(b)):
                out.append((u*v*c,V,f+g+(h,),d+e+(massmask(word),)))
    if len(word)==3:
        a,b,c=map(external,word)
        for h,V,f in [(2,b,(a,c)),(-1,a,(b,c)),(-1,c,(a,b))]:
            out.append((h,V,(f,),(massmask(word),)))
    return out
def insert(parts,blocks):
    # insert photon at every position, with all propagator momenta outgoing
    n=len(parts)
    c=prod(row[0] for row in blocks)
    v=[row[1] for row in blocks]
    f=sum((row[2] for row in blocks),())
    d=sum((row[3] for row in blocks),())
    for pos in range(n+1):
        vertices=v[:pos]+[photon]+v[pos:]
        w=[vertices[0]];poles=list(d)
        for j in range(1,n+1):
            ids=(0,)+sum(parts[:j],()) if j<=pos else (1,)+sum(parts[j-1:],())
            w.extend((K(ids),vertices[j]))
            poles.append(massmask(ids))
        yield c*(-1)**(n-pos),tuple(w),f,tuple(sorted(poles))
@lru_cache(None)
def tree(word):
    a,b,c=word
    out=[]
    for parts in [((a,),(b,),(c,)),((a,b),(c,)),((a,),(b,c)),(word,)]:
        for blocks in product(*(gl(h) for h in parts)):
            out.extend(insert(parts,blocks))
    assert len(out)==64
    return out

@lru_cache(None)
def ghost(a,b,k):
    # c(a), cbar(b), gluon k, stripped of the common overall phase.
    # rows stored as (basis 0,1,2,3, color_word index, monomial)
    ans=[]
    def push(family,colors,parts,blocks):
        for c,w,f,d in insert(parts,blocks):
            for col,v in colors.items():
                ans.append((family,orders.index(col),(v*c,w,f,d)))
    D=(1,K((b,)),(),(massmask((a,b)),))
    V=(1,external(k),(),())
    left={(k,a,b):1,(k,b,a):-1}
    right={(a,b,k):1,(b,a,k):-1}
    push(0,left,((k,),(a,b)),(V,D))
    push(0,right,((a,b),(k,)),(D,V))
    all3=(a,b,k);t=massmask(all3)
    for h,v,f in three(V[1],K((k,)),D[1],K((a,b))):
        push(1,{**left,**{q:-r for q,r in right.items()}},(all3,),((h,v,(f,),(t,*D[3])),))
    CA={(k,a,b):1,(a,k,b):-1,(b,k,a):-1,(b,a,k):1}
    CB={(a,k,b):1,(a,b,k):-1,(k,b,a):-1,(b,k,a):1}
    push(2,CA,(all3,),((1,K((b,)),((K((a,k)),V[1]),),(t,massmask((a,k)))),))
    push(3,CB,(all3,),((1,K((b,k)),((K((b,)),V[1]),),(t,massmask((b,k)))),))
    return ans

def close(u,v):
    c,w,f,d=u;h,t,g,e=v
    word=[K((0,)),*w,K((1,)),*reversed(t)]
    lines=list(f+g);power=0
    # Eliminate contracted scalar indices until only paired gamma-indices remain.
    while True:
        i=next((i for i,ab in enumerate(lines) if any(type(x)==int for x in ab)),None)
        if i is None:break
        a,b=lines.pop(i)
        if type(a)!=int:a,b=b,a
        if a==b:power+=1;continue
        if a in word:word[word.index(a)]=b
        else:
            j=next(j for j,xy in enumerate(lines) if a in xy)
            x,y=lines.pop(j)
            lines.append((b,y if a==x else x))
    vec=[];names={}
    def token(x):
        if type(x)==int:return names.setdefault(x,8+len(names))
        vec.append(x);return len(vec)-1
    template=tuple(token(x) for x in word)
    assert len(vec)<=8 and len(vec)%2==0
    count=len(vec)//2+len(lines)
    assert count in (2,3,4)
    return c*h*2**(4-count),power,template,tuple(vec),tuple(lines),tuple(sorted(d+e))
@lru_cache(None)
def wick(template):
    words={(0,template):1}
    while True:
        out=Counter()
        for (power,w),c in words.items():
            idx=[k for k,a in enumerate(w) if a>=8]
            if not idx:
                out[power,w]+=c
                continue
            n=len(w)
            end,start=min(((j-i)%n,i) for i in idx for j in idx if i!=j and w[i]==w[j])
            t=w[start:]+w[:start]
            inside=t[1:end];tail=t[end+1:]
            k=len(inside)
            out[power+1,inside+tail]+=c*(-1)**k
            for h,v in enumerate(inside):
                out[power,(v,)+inside[:h]+inside[h+1:]+tail]+=2*(-1)**(k-h-1)*c
        if out==words:break
        words={k:c for k,c in out.items() if c}
    final=Counter()
    for (power,w),coef in words.items():
        for sign,t in pair(w):
            final[power,tuple(sorted(tuple(sorted(p)) for p in t))]+=coef*sign
    return [(p,t,c) for (p,t),c in final.items() if c]
@lru_cache(None)
def dbl(x,y):
    return sum(((x[i]*y[j]+x[j]*y[i])*p for (i,j),p in zip(pairs,ctx(5).gens()) if x[i]*y[j]+x[j]*y[i]),ctx(5).constant(0))
@lru_cache(None)
def mass(m):
    x=tuple(int(bool(m&(1<<i))) for i in range(5))
    return dbl(x,x)/2
@lru_cache(maxsize=8192)
def core(template,vec):
    out=defaultdict(lambda:ctx(5).constant(0))
    for p,t,c in wick(template):
        terms=[dbl(vec[a],vec[b]) for a,b in t]
        if all(terms):out[p]+=c*prod(terms)
    return tuple((p,v) for p,v in out.items() if v)
def trace(u,v):
    c,n,w,x,h,d=close(u,v)
    for a,b in h:
        t=dbl(a,b)
        if not t:return
        c*=t
    for p,V in core(w,x):yield p+n,c*V,d

def color(i,j):
    a,b=orders[i],orders[j]
    n=sum(b.index(x)<b.index(y) for x,y in combinations(a,2))
    return 4,2*(n-3),int(i==j)-n+2

if __name__=='__main__':
    import time
    t=time.time();print('ghost',len(ghost(2,3,4)))
    sm=[ctx(5).constant(0) for _ in range(5)]
    for i,a in enumerate(orders):
        for u,v in product(tree(orders[0]),tree(a)):
            for n,V,d in trace(u,v):sm[n]+=V
        print(i,time.time()-t,core.cache_info(),wick.cache_info(),[len(f) for f in sm],flush=True)
