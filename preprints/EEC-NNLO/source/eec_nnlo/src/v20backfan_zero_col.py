"""Partial fractions on the conditional angular sphere. All entries rational."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(875)
from functools import lru_cache
from itertools import product
from collections import Counter,defaultdict
from v20input import Q,save_lines,results
import json,time,gzip,sys

# x + y = A; x + R = B; R - y = t s.
# Q_i = Q_j*m + const*sign.
def relation(i,j):
    return {(4,5):(-1,1,(1,)),(5,4):(-1,1,(1,)),
            (4,6):(-1,1,(3,)),(6,4):(-1,1,(3,)),
            (5,6):(1,-1,(0,7)),(6,5):(1,1,(0,7))}[i,j]

def shift(t,*u):
    v=list(t)
    for i,x in u:v[i]+=x
    return tuple(v)

@lru_cache(None)
def local(t):
    neg=[j for j in (4,5,6)if t[j]<0]
    pos=[j for j in (4,5,6)if t[j]>0]
    if len(neg)<=1 and (not pos or not neg and pos==[4]):return ((t,1),)
    res=Counter()
    def put(g,f):
        for v,s in local(g):res[v]+=s*f
    if pos:
        j=neg[0] if neg else 4
        i=next(i for i in pos if i!=j)
        m,sg,u=relation(i,j)
        put(shift(t,(i,-1),(j,1)),m)
        put(shift(t,(i,-1),*((k,1)for k in u)),sg)
    else:
        i,j=neg[:2]
        m,sg,u=relation(i,j)
        q=shift(t,*((k,-1)for k in u))
        put(shift(q,(i,1)),sg)
        put(shift(q,(j,1)),-m*sg)
    return tuple((k,z)for k,z in res.items()if z)

def make(cols):
    t0=time.time()
    f=results/'v20backfan_zero.jsonl.gz'
    A=defaultdict(Q);n=0
    for c,v,q in map(json.loads,gzip.open(f)):
        if c not in cols:continue
        n+=1
        R=[local(tuple(v[i:i+7])+(0,))for i in (0,7,14)]
        z=Q(q)
        for (a,x),(b,y),(d,w)in product(*R):
            p=tuple(sorted([a[:7],b[:7],d[:7]]))
            A[c,p,v[21]+a[7]+b[7]+d[7],v[22]]+=z*(x*y*w)
    print(n,len(A),'time',round(time.time()-t0,2),flush=True)
    A={k:v for k,v in A.items()if v}
    print('after',len(A),Counter(sum(int(v<0)for m in p for v in m[4:])for c,p,x,y in A),flush=True)
    print('triples',Counter(tuple(sorted(i for m in p for i,d in enumerate(m[4:])if d<0))for c,p,x,y in A),flush=True)
    if len(cols)==7:
        save_lines(results/'v20backfan_zero_col.jsonl.gz',([c,p,x,y,str(v)]for (c,p,x,y),v in sorted(A.items())))
    return A
if __name__=='__main__':make(list(map(int,sys.argv[1:]))or list(range(7)))
