"""Ordered rapidity gaps in a measured-leg frame, top RR log residue."""
from v20rfseven_guard import install
if __name__=='__main__':install(870)
from v20input import getlines,results,colors,save_lines
from itertools import permutations,combinations,product
from collections import Counter,defaultdict
from functools import lru_cache
import time,json
from flint import ctx,fmpq as Q
import numpy as np
ctx.threads=1
E=tuple(combinations(range(5),2))
L=tuple(permutations((2,3,4)))
K=tuple(combinations((1,2,3),2))
def mask(i,j):return 2**i+2**j
def ends(m):return (m&-m).bit_length()-1,m.bit_length()-1
def deg(i,j):
    return tuple(int(h<i or h>=j)for h in range(4))
DD=np.array([deg(*e)for e in E],dtype=np.int16)
def shift(e,r):
    o=(0,4,*(r.index(i)+1 for i in (2,3,4)))
    ei=[tuple(sorted((o[i],o[j])))for i,j in E]
    a=tuple(ei.index(k)for k in E)
    f=tuple(sorted(sum(2**o[k]for k in range(5)if m>>k&1)for m in e))
    return a,f

def candidates(cutoff=2,sources=('RR',)):
    for id,(e,R) in enumerate(getlines('RR')):
        terms=tuple(dict.fromkeys(row[2]for row in R))
        m=np.frombuffer(''.join(terms).encode(),dtype=np.uint8).reshape(-1,10).astype(np.int16)-48
        for r in L:
            a,f=shift(e,r)
            tab=m[:,a]
            rest=np.array([deg(*ends(j))for j in f]).sum(0)-cutoff-tab@DD
            idx=np.flatnonzero((rest>=0).all(axis=1))
            if len(idx):
                yield id,R,f,((terms[i],tuple(map(int,tab[i])),tuple(map(int,rest[i])))for i in idx)
def info():
    counts=Counter();total=0;supports=set()
    for i,R,f,w in candidates():
        supports.add(f)
        for _,m,r in w:
            counts[r]+=1;total+=1
    print(total,len(supports),len(counts),counts.most_common(28),max(map(sum,counts)),np.max(list(counts),axis=0),flush=True)


Z=(0,)*7
def mono(j=None,k=None,b=0):
    return (*(int(i==j)for i in (1,2,3)),*(int(i==k)for i in K),b)
def add(a,b):
    return tuple(i+j for i,j in zip(a,b))
def scale(a,n):return tuple(i*n for i in a)
def conv(P,Q):
    V=defaultdict(lambda:defaultdict(int))
    for i,A in P.items():
        for j,B in Q.items():
            if i&j:continue
            C=V[i|j]
            for d,n in A.items():
                for e,m in B.items():C[add(d,e)]+=n*m
    return {i:{d:n for d,n in v.items()if n}for i,v in V.items() if v}

@lru_cache(None)
def raw(mask0):
    a,c=ends(mask0);d0=deg(a,c)
    out=defaultdict(lambda:defaultdict(int))
    for i,j in E:
        if mask(i,j)&mask0!=mask(i,j):continue
        d=deg(i,j);v=[u-w for u,w in zip(d,d0)]
        assert min(v)>=0
        ix=sum(g<<k for k,g in enumerate(v))
        out[ix][mono(j)]+=1
        if i and j<4:
            z=(1<<j)-(1<<i)
            assert ix&z==0
            out[ix|z][mono(k=(i,j))]-=1
    assert out.pop(0)=={mono(c):1}
    return mono(c),{i:{add(d,scale(mono(c),-1)):n for d,n in p.items()}for i,p in out.items()}

@lru_cache(None)
def series(I,p,b=0):
    lead,rr=raw(I)
    T={0:{scale(lead,p):1}};x=T
    for k in range(1,5):
        x=conv(conv(x,rr),{0:{Z:Q(p+1-k,k),mono(b=1):Q(b,k)}})
        if not x:break
        for l,R in x.items():
            P=T.setdefault(l,{})
            for d,a in R.items():P[d]=P.get(d,0)+a
    return T
def pieces(F,m,rem,order):
    L={0:{Z:1}}
    U=Counter({mask(*e):v for e,v in zip(E,m)if v})
    U.subtract(F)
    for I,p in U.items():
        if p:L=conv(L,{i:R for i,R in series(I,p).items() if i&rem==i})
    S=series(31,-order-1,-2)
    out=defaultdict(Q)
    for i,p in L.items():
        for d,n in p.items():
            for e,h in S.get(i^rem,{}).items():out[add(d,e)]+=n*h
    return {d:n for d,n in out.items()if n}
def collect():
    out={k:defaultdict(Q)for k in (2,3)}
    tags=0;origin=None;count=Counter()
    for i,R,F,w in candidates():
        if origin!=i:
            src=defaultdict(list)
            origin=i
            for c,j,h,a,b in R:src[h].append((c,j,Q(a,b)))
        for m,v,r in w:
            tags+=1;assert max(r)<=1
            rem=sum(k<<l for l,k in enumerate(r))
            for k in ([2,3] if rem==15 else [2]):
                for d,n in pieces(F,v,rem if k==2 else 0,k).items():
                    assert sum(d[:6])==-k
                    for c,t,h in src[m]:
                        out[k][(c,t+d[-1],d[:6])]+=n*h
                        count[k]+=1
    print('candidates',tags,'routed',dict(count))
    Y={}
    for k,D in out.items():
        S=[[c,j,p,str(q)]for (c,j,p),q in sorted(D.items())if q]
        print(k,len(D),len(S),S[:40])
        Y[k]=S
    return Y
if __name__=='__main__':
    T=collect()
    (results/'v20backrad_q.json').write_text(json.dumps(T,indent=1)+'\n',encoding='utf8')

