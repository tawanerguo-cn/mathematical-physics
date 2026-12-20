"""Common colour directions in the *input*, independently of the pole reduction."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(950)
from v20rpair_run5 import *
from itertools import product,groupby
from heapq import merge
from math import gcd
from functools import reduce,lru_cache
weights=(1,143,3725,44569,329702)
@lru_cache(50000)
def prim(v):
    g=reduce(gcd,v,0)
    if not g:return v
    if next(x for x in v if x)<0:g=-g
    return tuple(x//g for x in v)
def crossed(u,v):
    return (u[1]*v[2]-u[2]*v[1],u[2]*v[0]-u[0]*v[2],u[0]*v[1]-u[1]*v[0])
def dot(x,y):return sum(i*j for i,j in zip(x,y))
def stream(c):
    with (build/f'v20rpair_src5_{c}.txt').open('r',encoding='ascii')as f:
        for x in f:
            z=tuple(map(int,x.split()));yield z
def joint(S):
    T=merge(*(stream(c)for c in S),key=lambda z:z[1:7])
    for E,L in groupby(T,key=lambda z:z[1:7]):
        A={}
        for z in L:
            p=z[1:21];L=A.setdefault(p,[None]*len(S));j=S.index(z[0])
            L[j]=z[21:] if L[j] is None else tuple(x+y for x,y in zip(L[j],z[21:]))
        for L in A.values():
            for i,z in enumerate(L):
                if z is None:L[i]=(0,)*8
        yield E,A
def classify():
    V=Counter();R=Counter();T=Counter();J=Counter()
    for E,A in joint([0,1,2]):
        for p,L in A.items():
            w=p[-1]
            T[w]+=1
            a=b=None
            for v in zip(*L):
                if not any(v):continue
                if a is None:a=v;continue
                if b is None:
                    y=crossed(a,v)
                    if any(y):b=y
                elif dot(b,v):break
            else:
                if a is None:T[w]-=1
                elif b is None:V[prim(a),w]+=1
                else:R[prim(b),w]+=1
    return T,V,R
def best():
    for c in range(3):source(c);gc.collect()
    T,V,R=classify()
    C={a for a in product(range(-5,6),repeat=3)if any(a)and prim(a)==a}|set(a for a,j in R)
    flat=sorted({a for a,j in V if V[a,j]*weights[j]>1e5})
    for i,v in enumerate(flat):
        for w in flat[:i]:
            a=prim(crossed(v,w))
            if any(a):C.add(a)
    scores=[]
    for a in C:
        t=T.copy()
        for (v,k),n in V.items():
            if not dot(v,a):t[k]-=n
        for k in t:t[k]-=R[a,k]
        lab=[t[k]for k in range(5)]
        scores.append((sum(x*y for x,y in zip(lab,weights)),a,lab))
    scores.sort()
    opt=[]
    for cost,z,row in scores:
        if len(opt)==1 and not any(crossed(z,opt[0][1])):continue
        if len(opt)==2 and not dot(z,crossed(opt[0][1],opt[1][1])):continue
        opt.append((cost,z,row))
        if len(opt)==3:break
    print('optimal',opt,flush=True)
    data=dict(total=dict(T),lines=len(V),planes=len(R),top=scores[:20],basis=opt)
    (results/'v20rpair_color5.json').write_text(json.dumps(data,indent=2)+'\n',encoding='utf8')
    return opt
if __name__=='__main__':best()
