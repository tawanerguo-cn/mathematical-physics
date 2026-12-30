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
def shift(e,r,mirror=False):
    o=(*((4,0) if mirror else (0,4)),*(r.index(i)+1 for i in (2,3,4)))
    ei=[tuple(sorted((o[i],o[j])))for i,j in E]
    a=tuple(ei.index(k)for k in E)
    f=tuple(sorted(sum(2**o[k]for k in range(5)if m>>k&1)for m in e))
    return a,f

def candidates(cutoff=2,unsat=1,mirror=False):
    for id,(e,R) in enumerate(getlines('RR')):
        terms=tuple(dict.fromkeys(row[2]for row in R))
        m=np.frombuffer(''.join(terms).encode(),dtype=np.uint8).reshape(-1,10).astype(np.int16)-48
        for r in L:
            if unsat in (1,2) and r[unsat-1]>r[unsat]:continue
            a,f=shift(e,r,mirror)
            tab=m[:,a]
            rest=np.array([deg(*ends(j))for j in f]).sum(0)-cutoff-tab@DD
            idx=np.flatnonzero((np.delete(rest,unsat,axis=1)>=0).all(axis=1))
            if len(idx):
                yield id,R,f,((terms[i],tuple(map(int,tab[i])),tuple(map(int,rest[i])))for i in idx)


from flint import fmpq_poly as P
from functools import cache
b=P([0,1]);one=P([1])
# [k1^2,k2^2,k3^2,2k1.k2,2k1.k3,2k2.k3,r,1+r,Y+rX,C]
z=(0,)*10
def plus(*args):return tuple(map(sum,zip(*args)))
def scaled(a,p):return tuple(i*p for i in a)
def diff(a,b):return tuple(i-j for i,j in zip(a,b))
def tag(i):return tuple(int(j==i) for j in range(10))
r=tag(6);s=tag(7);a=tag(8);c=tag(9)
def x(i):return tag(i-1)if 0<i<4 else z
def g(i,j):return tag(3+K.index((i,j)))

@cache
def source(u,m):
    # 32 -> 1+V, 33 -> 1+U. All masks use frame order 0,1,2,3,4.
    if m in (32,33):
        l,h=0,4
        use=[(i,4)for i in range(4)]if m==32 else [(0,j)for j in range(1,5)]
        hasPair=(u==0 and m==32)or(u==3 and m==33)
    else:
        l,h=ends(m)
        use=[(i,j)for i,j in E if mask(i,j)&m==mask(i,j)]
        hasPair=(u,u+1)in use
    d0=deg(l,h)
    rr=diff(r,x(3))if u==3 else r
    lead=x(h)
    if hasPair:
        if h==u+1 and l==u and u in (1,2):lead=c
        elif h==u+1 and l<u:lead=s if u==3 else a
        elif l==u and h>u+1:lead=plus(lead,s)
    terms=defaultdict(Counter)
    for i,j in use:
        e=diff(deg(i,j),d0)
        for n in range(3 if i and j<4 else 1):
            f=[k+n*int(i<=t<j)for t,k in enumerate(e)]
            off=f[u];f[u]=0
            w=x(j)if n==0 else x(i)if n==2 else g(i,j)
            terms[tuple(f)][plus(w,scaled(rr,off))]+=(-1)**n
    raw=terms.pop((0,)*4)
    if lead==a:expect={x(h):1,plus(r,x(h-1)):1}
    elif lead==c:expect={x(h):1,plus(r,g(l,h)):-1,plus(r,r,x(l)):1}
    elif hasPair and (lead==s or (l==u and h>u+1)):
        expect={x(h):1,plus(r,x(h)):1}
    else:expect={lead:1}
    assert raw==expect,(u,m,lead,raw,expect)
    return lead,tuple((d,diff(y,lead),j)for d,U in terms.items()for y,j in U.items())
def fits(t,b):return all(i<=j for i,j in zip(t,b))
@lru_cache(25000)
def parts(u,m,k,rem,order):
    lead,raw=source(u,m)
    term=tuple((d,y,j)for d,y,j in raw if fits(d,rem))
    start=scaled(lead,k)
    S={((0,)*4,start):one}
    last=Counter({((0,)*4,start):1})
    coef=one
    expo=-2*b+k if m>=32 else P([k])
    for i in range(1,sum(rem)+1):
        coef=coef*(expo+1-i)/i
        if not coef or not last or not term:break
        U=Counter()
        for (d,y),j in last.items():
            for e,v,l in term:
                D=plus(d,e)
                if fits(D,rem):U[D,plus(y,v)]+=j*l
        last=U
        for key,n in U.items():S[key]=S.get(key,0)+coef*n
    return S
def collect(u,order,mirror=False):
    out=defaultdict(lambda:P([]))
    for i,R,F,w in candidates(cutoff=order,unsat=u,mirror=mirror):
        src=defaultdict(lambda:P([]))
        for col,j,h,x0,y0 in R:src[h,col]+=P([0]*j+[Q(x0,y0)])
        weights=defaultdict(list)
        for (m,col),q in src.items():weights[m].append((col,q))
        for m,v,r0 in w:
            rem=list(r0);power=rem[u];rem[u]=0;rem=tuple(rem)
            rr=diff(r,x(3))if u==3 else r
            V={((0,)*4,scaled(rr,-power)):one}
            U=Counter({mask(*e):l for e,l in zip(E,v)if l})
            U.subtract(F)
            U.update({32:-order-1,33:-order-1})
            for I,k in U.items():
                if not k:continue
                T=parts(u,I,k,rem,order)
                W=defaultdict(lambda:P([]))
                for (d,h),l in V.items():
                    for (e,m0),n in T.items():
                        D=plus(d,e)
                        if fits(D,rem):W[D,plus(h,m0)]+=l*n
                V=W
            for (d,h),l in V.items():
                if d!=rem:continue
                assert sum(h[:6])+sum(h[8:])==-order,(u,d,h)
                for col,q in weights[m]:out[col,h]+=q*l
    return [[col,h,list(map(str,P0.coeffs()))]for (col,h),P0 in sorted(out.items())if P0]
def run(mirror=False):
    stamp='m' if mirror else 't'
    t0=time.monotonic()
    for u in (1,2,0,3):
        for order in (2,3):
            D=collect(u,order,mirror)
            print(u,order,len(D),round(time.monotonic()-t0,2),flush=True)
            print(Counter(tuple(h[-2:])for col,h,p in D),flush=True)
            (results/f'v20backrad_{stamp}_{u}_{order}.json').write_text(json.dumps(D)+'\n',encoding='utf8')
if __name__=='__main__':
    import sys
    run('--mirror' in sys.argv)

