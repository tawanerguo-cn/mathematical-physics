"""Exact shuffle, reflection, and product relations for Reg G_{0,1,2}(1)."""
from collections import Counter
from itertools import product
from fractions import Fraction as F
from functools import lru_cache
from flint import fmpq_mat,fmpq
from v20vseries_half import plus,mul,shuffle,mzv,normal,scale
from v20vseries_uvint import ZETA

def words(n):return list(product(range(3),repeat=n))
@lru_cache(None)
def reflect(t):
    """Path reversal using x -> 2(1-x)/(2-x), including both tangent scales."""
    v={}
    for w in product(*[((1-i,2)if i<2 else (2,)) for i in reversed(t)]):
        sign=(-1)**(len(w)+w.count(2))
        for a in range(len(w)+1):
            if a and w[a-1]!=1:break
            for b in range(len(w)-a+1):
                if b and w[-b]!=0:break
                q=mul({(2,)*a:1},{(2,)*b:1})
                plus(v,mul(q,{w[a:len(w)-b]:1}),sign)
    return v
 
def signed_word(w):
    """For C(w)=(-1)^len(w) G_{1-reverse(w)}(1), return signed nested-sum indices."""
    seq=[];n=0;prev=1
    for v in w[::-1]:
        n+=1
        a=1-v
        if a:seq.append((n,prev*a));prev=a;n=0
    if n:return None
    return tuple(seq)
def cw(u):
    w=[];a=1
    for n,y in u:
        a*=y
        w.extend([1]*(n-1)+[1-a])
    return tuple(w[::-1])
@lru_cache(None)
def stuffle(a,b):
    if not a:return ((b,1),)
    if not b:return ((a,1),)
    c=Counter()
    for w,k in stuffle(a[1:],b):c[(a[0],)+w]+=k
    for w,k in stuffle(a,b[1:]):c[(b[0],)+w]+=k
    for w,k in stuffle(a[1:],b[1:]):c[((a[0][0]+b[0][0],a[0][1]*b[0][1]),)+w]+=k
    return tuple(c.items())

def stuffle_identities(n):
    for r in range(1,n//2+1):
        for v in words(r):
            a=signed_word(v)
            if not a or (a[0]==(1,1) and len(a)>1):continue
            for w in words(n-r):
                b=signed_word(w)
                if not b or b[0]==(1,1):continue
                t=dict(shuffle(v,w))
                for u,k in stuffle(a,b):
                    plus(t,{cw(u):1},-k*(-1)**(len(a)+len(b)-len(u)))
                yield t
    for w in product((0,1),repeat=n):
        a=signed_word(w)
        if not a or a[0][0]<2:continue
        t={w:-F(2)**(len(a)-n)}
        for signs in product((-1,1),repeat=len(a)):
            p=cw(tuple((j[0],b)for j,b in zip(a,signs)))
            plus(t,{p:1})
        yield t

def identities(n):
    yield from stuffle_identities(n)
    for w in words(n):
        if not 2 in w:
            y={w:1}
            for i,t in normal(mzv(w)).items():plus(y,ZETA[i],-t)
            yield y
        if w[0]==1 or w[-1]==0:
            yield dict(shuffle(w[:1],w[1:])if w[0]==1 else shuffle(w[:-1],w[-1:]))
        yield plus({w:1},reflect(w),-1)
    if n==2:
        yield {(0,2):1,(0,1):F(-1,2),(2,2):-1}
    if n==3:
        yield plus({(0,0,2):1,(0,0,1):F(-7,8),(2,2,2):-1},
                 dict(shuffle((0,1),(2,))),F(-1,2))

ln2={(2,):-1}
sq=mul(ln2,ln2)
TARGET=(*ZETA,ln2,sq,mul(sq,ln2),mul(ZETA[1],ln2),mul(sq,sq),
        mul(ZETA[1],sq),mul(ZETA[2],ln2),{(0,0,0,2):-1})
WEIGHT=(0,2,3,4,1,2,3,3,4,4,4,4)
@lru_cache(None)
def quotient(n):
    wds=words(n)
    zs=[i for i in range(len(TARGET))if WEIGHT[i]==n]
    A=[]
    for k in range(1,n+1):
        for q in identities(k):
            if not q:continue
            for x in words(n-k):
                u=mul(q,{x:1})
                A.append([fmpq(str(u.get(w,0)))for w in wds]+[0]*len(zs))
    for j in zs:
        A.append([TARGET[j].get(w,0)for w in wds]+[-int(i==j)for i in zs])
    mat,rank=fmpq_mat(A).rref()
    assert rank==len(wds),(n,rank)
    names=wds+zs
    basis={w:{w:F(1)}for w in wds}
    for i in range(rank):
        j=next(k for k in range(len(names))if mat[i,k])
        assert j<len(wds)
        basis[names[j]]={names[k]:F(str(-mat[i,k]))for k in range(j+1,len(names))if mat[i,k]}
    return basis
def reduce(v):
    t={}
    for w,c in v.items():plus(t,quotient(len(w))[w],c)
    return t
