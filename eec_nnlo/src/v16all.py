from v16geom import *
from itertools import combinations
from collections import defaultdict
from multiprocessing import Pool
import time
def transform(E):
    best=None
    for i,j in combinations(range(5),2):
        for p in perms:
            legs=(i,j,*[k for k in range(5) if k not in (i,j)])
            d=dict(zip(legs,p))
            e=tuple(sorted(sum(1<<d[k]for k in range(5)if a>>k&1)for a in E))
            if best is None or e<best[0]:best=(e,d)
        e,d=best;best=None
        yield e,tuple(edges.index(tuple(sorted((d[a],d[b]))))for a,b in edges)
@lru_cache(None)
def trans(E):
    out=[]
    for e,p in transform(E):
        out.append((e,tuple(p.index(i)for i in range(10))))
    return out
def group():
    bank=defaultdict(set)
    for src in ('RRg','RRi','RRq','RRs'):
        raw=defaultdict(set)
        for _,_,E,N in rrblocks(src):
            raw[tuple(E)].update(tuple(map(int,e))for e,c in N.terms())
        for E,S in raw.items():
            for e,p in trans(E):bank[e].update(tuple(m[i] for i in p) for m in S)
        print(src,len(bank),flush=True)
    return bank
def zerojets(P,V,B):
    # valuations of divided Taylor coefficients
    a=defaultdict(list)
    for f,j in zip(P[2:],(2,3)):
        d=defaultdict(set)
        for e,c in f.terms():
            r=tuple(map(int,e));s=r[-11:-1]
            if any(s):d[s].add(r[:-11])
        for s,E in d.items():
            a[s].append(np.min(V@np.array(list(E)).T,axis=1)-B[:,j])
    return {s:np.min(L,axis=0) for s,L in a.items()}
def audit(pair):
    ext,S=pair
    V,B,E,L=geom(ext)
    cost=zerojets(factors(ext),V,B)
    @lru_cache(None)
    def dp(e):
        if not any(e):return np.zeros(len(V),int)
        return np.min([v+dp(tuple(i-j for i,j in zip(e,s)))for s,v in cost.items()if all(i>=j for i,j in zip(e,s))],axis=0)
    A=E+np.array([dp(m) for m in sorted(S)])
    W=A.min(axis=0)
    assert min(L)>=0 and np.all(W[L==0]>0)
    return dict(masks=ext,count=len(S),rays=V.tolist(),slope=L.tolist(),lower=W.tolist(),need=int(np.maximum(1-W,0).sum()),orders=dict(sorted(Counter(np.maximum(1-A,0).sum(1).tolist()).items())))
if __name__=='__main__':
    start=time.time()
    bank=group()
    print(len(bank),sum(map(len,bank.values())),time.time()-start,flush=True)
    out=[]
    with Pool(5)as pool:
        for i,d in enumerate(pool.imap(audit,sorted(bank.items()))):
            out.append(d)
            if i%25==0:print(i,d['need'],time.time()-start,flush=True)
    print('degrees',Counter(d['need']for d in out),'max slope',max(max(d['slope'])for d in out),flush=True)
    (root/'results/v16all.json').write_text(json.dumps(out)+'\n')
