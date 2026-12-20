"""Exact level-four GPL quotient for the odd powers of the L chart.

Digits 0..4 stand for poles 0,1,i,-1,-i and use GPL signs.
"""
from v20vseries_half import shuffle
from v20backvv_odd import Q,plus,scale
from itertools import product
from functools import lru_cache
from collections import Counter

unit={():Q(1)}
def mul(x,y):
    t={}
    for a,i in x.items():
        for b,j in y.items():
            plus(t,dict(shuffle(a,b)),i*j)
    return t
def add(x,y,q=1):return plus(x.copy(),y,q)
def shufflepow(x,j):return mul(x,shufflepow(x,j-1))if j else unit
def wds(n,letters=range(5)):return product(letters,repeat=n)
@lru_cache(None)
def sm(w):
    v=[];i=0;b=0
    for a in w:
        i+=1
        if a:v.append((i,(b-a+1)%4));b=a-1;i=0
    return None if i else tuple(v)
def word(seq):
    a=0;w=[]
    for n,b in seq:
        a=(a-b)%4
        w.extend([0]*(n-1)+[a+1])
    return tuple(w)
@lru_cache(None)
def stuffle(u,v):
    if not u:return ((v,1),)
    if not v:return ((u,1),)
    d=Counter()
    for w,t in stuffle(u[1:],v):d[u[:1]+w]+=t
    for w,t in stuffle(u,v[1:]):d[v[:1]+w]+=t
    for w,t in stuffle(u[1:],v[1:]):d[((u[0][0]+v[0][0],(u[0][1]+v[0][1])%4),)+w]+=t
    return tuple(d.items())

Z2={(0,1):Q(-1)};Z3={(0,0,1):Q(-1)}
L={(3,):Q(1)}
Ip={(2,):Q(2),(4,):Q(-2)}
Icat={(0,2):Q(1,2),(0,4):Q(-1,2)}
def relations(n):
    for w in wds(n):
        if w[0]==1:
            yield dict(shuffle((1,),w[1:]))
        elif not w[-1]:
            yield dict(shuffle(w[:-1],(0,)))
        else:
            # (1-t)/(1+t), no tangential corrections for admissible words.
            d={w:1}
            for q in product(*[((a^1,3)if a<2 else (3,)if a==3 else (6-a,3))for a in reversed(w)]):
                plus(d,{q:1},-(-1)**(n+q.count(3)))
            yield d
            if set(w)<={0,1,3}:
                d={w:1}
                for q in product(*[((0,)if not a else (1,3)if a==1 else (2,4))for a in w]):
                    plus(d,{q:1},-2**w.count(0))
                yield d
    for r in range(1,n//2+1):
        for a in wds(r):
            u=sm(a)
            if not u or (a[0]==1 and r>1):continue
            for b in wds(n-r):
                v=sm(b)
                if not v or b[0]==1:continue
                d=dict(shuffle(a,b))
                for p,k in stuffle(u,v):plus(d,{word(p):1},-k*(-1)**(len(u)+len(v)-len(p)))
                yield d
    if n==2:yield add(mul(Ip,Ip),Z2,6)
    if n==3:yield add({(0,0,2):1,(0,0,4):-1},mul(Ip,Z2),Q(-3,8))
    if n==4:yield add({(0,0,0,1):1},mul(Z2,Z2),Q(2,5))

@lru_cache(None)
def priority(w):
    return (int(w[0]==1 or not w[-1]),int(2 in w or 4 in w),int(3 in w),w)
def normalize(row,B):
    out={}
    for w,a in row.items():plus(out,B.get(w,{w:Q(1)}),a)
    return out
@lru_cache(None)
def quotient(n):
    if not n:return {}
    tri={}
    def addrow(row):
        row={w:Q(v)for w,v in row.items()if v}
        while row:
            a=max(row,key=priority);r=row.pop(a)
            if a not in tri:
                tri[a]=scale(row,-Q(1)/r)
                return
            plus(row,tri[a],r)
    for i in range(1,n):
        for w,v in quotient(i).items():
            e={w:1}
            plus(e,v,-1)
            for b in wds(n-i):addrow(mul(e,{b:1}))
    for row in relations(n):addrow(row)
    B={}
    for w in sorted(tri,key=priority):B[w]=normalize(tri[w],B)
    return B
@lru_cache(None)
def reduce_word(w):
    return quotient(len(w)).get(w,{w:Q(1)})
@lru_cache(None)
def reg_h(w):
    # h=1-u^2, log(1-u)=log h-log 2 + o(1).
    r={}
    for j in range(len(w)+1):
        if j and w[j-1]!=1:break
        plus(r,dict(shuffle((3,)*j,w[j:])),(-1)**j)
    return r
@lru_cache(None)
def lift(key,zi):
    # J(-1,w) has 1/i extracted. Coefficients of even/odd periods stay separate.
    if key[0]=='C':
        x={tuple(3 if a==-1 else a for a in key[1]):Q(1)}
    else:
        _,b,t=key
        roots=(1,3)if b==1 else (2,4)
        x={}
        for q in product(*[((0,)if a==0 else (1,3)if a==1 else (2,4))for a in t]):
            for j,r in enumerate(roots):plus(x,reg_h((r,)+q),Q((-1)**j*2**t.count(0),2))
    z=(unit,Z2,Z3,mul(Z2,Z2))[zi]
    x=mul(x,z)
    return normalize(x,quotient(len(next(iter(x)))))if x else {}
def reduce(row):
    """Sparse {(zeta_index,key): fmpq} into independent words, with 1/i for imag."""
    out=[{},{}]
    for (zi,key),q in row.items():
        v=key[:2]==('J',-1)
        plus(out[v],lift(key,zi),q)
    return tuple(out)
if __name__=='__main__':
    import time
    from v20rfseven_guard import install
    install(950)
    for n in range(1,5):
        t=time.monotonic()
        B=quotient(n)
        print(n,5**n-len(B),set(wds(n))-set(B),round(time.monotonic()-t,3),flush=True)

