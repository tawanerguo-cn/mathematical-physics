"""Exact tangential constants at u=0 for the physical image of v20vv.

All words use GPL signs. Concatenation corresponds to outer letter first.
H(w)=G(w;1/2) on letters 0,1. C(w)=Reg G(w;1).
"""
from collections import Counter,defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from flint import fmpq_mat,fmpq
import v20vv as vv
from v20vv_source import decode

@lru_cache(None)
def shuffle(u,v):
    if not u:return ((v,1),)
    if not v:return ((u,1),)
    r=Counter()
    for w,k in shuffle(u[1:],v):r[(u[0],)+w]+=k
    for w,k in shuffle(u,v[1:]):r[(v[0],)+w]+=k
    return tuple(r.items())

def plus(x,y,k=1):
    for a,b in y.items():
        t=x.get(a,0)+k*b
        if t:x[a]=t
        else:x.pop(a,None)
    return x
def mul(x,y):
    t={}
    for a,i in x.items():
        for b,j in y.items():
            for w,k in shuffle(a,b):t[w]=t.get(w,0)+i*j*k
    return {w:k for w,k in t.items()if k}
def scale(x,k):return {w:k*q for w,q in x.items()if k*q}
def swap(w):return tuple(1-i for i in w[::-1])
@lru_cache(None)
def endpoint(w):
    t={}
    for j in range(len(w)+1):
        plus(t,dict(shuffle(swap(w[:j]),w[j:])),(-1)**j)
    return t

one={():1}
Z2=scale(endpoint((0,1)),-1)
Z3=scale(endpoint((0,0,1)),-1)
Z4=scale(endpoint((0,0,0,1)),-1)
Z5=scale(endpoint((0,0,0,0,1)),-1)
Z23=mul(Z2,Z3)
Z22=mul(Z2,Z2)
ZETAS=(one,Z2,Z3,Z22,Z5,Z23)
ZNAMES=('1','zeta2','zeta3','zeta2^2','zeta5','zeta2*zeta3')
ZW=(0,2,3,4,5,5)

@lru_cache(None)
def mzv(w):
    """Shuffle-regularise both ends. Evaluate admissible MZV words up to weight 5."""
    if not w:return one
    if len(w)==1:return {}
    if w[0]==1 or w[-1]==0:
        decomp=dict(shuffle(w[:1],w[1:])if w[0]==1 else shuffle(w[:-1],w[-1:]))
        div=decomp.pop(w)
        v={}
        for t,k in decomp.items():plus(v,mzv(t),Q(-k,div))
        return v
    if w.count(1)>len(w)//2:
        return scale(mzv(swap(w)),(-1)**len(w))
    seq=[];n=0
    for i in w:
        n+=1
        if i:seq.append(n);n=0
    if len(seq)==1:
        return scale({2:Z2,3:Z3,4:scale(Z22,Q(2,5)),5:Z5}[seq[0]],-1)
    if len(w)==4:return scale(Z22,Q(1 if seq[0]==3 else 3,10))
    assert len(w)==5 and len(seq)==2
    a,b={2:(Q(9,2),-2),3:(Q(-11,2),3),4:(2,-1)}[seq[0]]
    return plus(scale(Z5,a),Z23,b)

def bitwords(n):return list(product((0,1),repeat=n))

@lru_cache(None)
def projection(n):
    """Eliminate half-argument words with shuffle and all path relations."""
    W=bitwords(n)
    Z=[i for i in range(6)if ZW[i]==n]
    rows=[]
    for r in range(1,n+1):
        for t in bitwords(r):
            delta=plus(endpoint(t).copy(),mzv(t),-1)
            if not delta:continue
            for u in bitwords(n-r):
                h=mul(delta,{u:1})
                rows.append([fmpq(str(h.get(w,0)))for w in W]+[fmpq(0)]*len(Z))
    for i in Z:
        rows.append([fmpq(str(ZETAS[i].get(w,0)))for w in W]+[fmpq(-int(i==j))for j in Z])
    table={w:{w:Q(1)}for w in W}
    if not rows:return table
    mat,rank=fmpq_mat(rows).rref()
    keys=W+Z
    for i in range(rank):
        j=next(k for k in range(len(keys))if mat[i,k])
        assert j<len(W)
        table[W[j]]={keys[k]:-Q(str(mat[i,k]))for k in range(j+1,len(keys))if mat[i,k]}
    return table

def normal(v):
    out={}
    for w,k in v.items():plus(out,projection(len(w))[w],k)
    return out

@lru_cache(None)
def anchor_hg(perm,h,g):
    """Frobenius constant, L=log(2u)=0, then log(t)=0. Reflect t if Y=s2."""
    i,j=perm[:2]
    if i==2:i=1;j=2 if j==1 else j
    if i==0:
        if g:return {}
        if j==1:return {}if h else one
        return endpoint(h)
    assert i==1
    if j==0:
        if h or set(g)-{0,3}:return {}
        # x=Y/Z -> infinity. w=x/(1+x). dt/t -> e0-e1, dt/(t+1) -> -e1.
        t={}
        for w in product(*[(0,1)if i==0 else (1,)for i in g]):
            plus(t,endpoint(w),(-1)**sum(w))
        return t
    assert j==2
    if set(g)-{0,2}:return {}
    return mul(endpoint(h),endpoint(tuple(i//2 for i in g)))

def anchor0(kind,item):
    if kind.startswith('qqg'):
        return anchor_hg(tuple(map(int,kind[3:])),tuple(item[0]),tuple(item[1]))
    v=one
    for a in item:
        if a<3:return {}
        if kind=='ggg':
            if a!=3:return {}
            b=Z2
        else:
            i,j,n=decode(a)
            if i==0 or (i==1 and j==2)or n%2:return {}
            b=scale(Z2,-1)if n==2 else scale(Z4,Q(-7,4))
        v=mul(v,b)
    return v

def leading(kind):
    """Slot (0,i)=Phi(T), slot (1,i)=K_{1,i}. Other K start with zero."""
    basis=vv.archive()['bases'][kind]['basis']
    rev=kind.startswith('qqg2')
    e=vv._plans()[0][kind]
    # At u=0 the surviving finite t poles are 0 and 1.
    out={};paths=[]
    for i,entry in enumerate(basis):
        p={():anchor0(kind,entry)}
        for j,a,c in e[i]:
            if a in (0,1):
                letter=1-a if rev else a
                for w,t in paths[j].items():
                    plus(p.setdefault((letter,)+w,{}),t,c)
        p={w:t for w,t in p.items()if t}
        paths.append(p)
        f={};g={}
        for w,t in p.items():
            plus(f,mul({w:1},t))
            b=(int(not rev),)+w
            h={b:1}
            if rev:plus(h,endpoint(b),-1)
            plus(g,mul(h,t))
        if f:out[0,i]=f
        if g:out[1,i]=g
    return out
@lru_cache(None)
def constants(kind):
    out={}
    for (a,i),v in leading(kind).items():
        for k,l in ((0,0),(1,0),(0,1),(2,0)):
            if max(map(len,v))+2*k+3*l>5:continue
            q=v
            if k:q=scale(mul(q,Z2 if k==1 else Z22),6**k)
            if l:q=mul(q,Z3)
            p=normal(q)
            if p:out[a,i,k,l]=p
    return out
