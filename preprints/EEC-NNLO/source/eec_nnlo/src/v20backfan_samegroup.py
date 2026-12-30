"""S3 orbits and projective Gaussian groups for the unreflected same-side residue."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(875)
from v20backfan_same import angular,energy,mu,idx,edges,results,P,Q
from collections import Counter,defaultdict
from functools import lru_cache
from itertools import permutations
from operator import itemgetter
import json,gzip,time,sys
single=(2,4,8)
pair=tuple(m for m in energy if m.bit_count()>1 and m<15)
def relabel(m,p):return sum(t for j,t in enumerate((1,*p,16)) if m>>j&1)
perm=tuple(tuple(idx[relabel(m,p)] for m in mu)for p in permutations(single))
def group(u):
    A=tuple(m for m in angular if u[idx[m]]<0)
    E=tuple(m for m in pair if u[idx[16+m]]<0)
    return A,E
@lru_cache(None)
def special(G):
    A,E=G
    # Diagonal and off-diagonal edges of the three by three Gram.
    comp=1
    for _ in range(3):
        for m in A:
            if m&comp:comp|=m
    if comp!=15:return None,()
    q=tuple(-int((m in A)or(m>=16 and m-16 in E)) for m in mu)
    reps=[(group(itemgetter(*p)(q)),p)for p in perm]
    key=min(k for k,p in reps)
    return key,tuple(itemgetter(*p)for k,p in reps if k==key)
@lru_cache(65536)
def orbit(u):
    # Expand F_{0ij} or F_{123} only once, before adjoining any auxiliary sources.
    for m in (7,11,13,14,15):
        if u[idx[m]]>0:
            out=Counter()
            for e in edges:
                if m&e!=e:continue
                z=list(u);z[idx[m]]-=1;z[idx[e]]+=1
                out.update(dict(orbit(tuple(z))))
            return tuple(out.items())
    G,P=special(group(u))
    if not P:return ()
    v=min(f(u)for f in P)
    return (((G,v),1),)
def packed(u,A,E):
    edges0=tuple(max(0,u[idx[m]])for m in edges)
    n=tuple(u[idx[16+i]]for i in single)+tuple(-u[idx[m]] for m in A)
    w=tuple(u[idx[16+i]]for i in E+(15,))
    return edges0,n,w
def groups():
    t=time.perf_counter();g=defaultdict(lambda:defaultdict(lambda:P([])))
    for i,(k,c,j,v,q)in enumerate(map(json.loads,gzip.open(results/'v20backfan_same.jsonl.gz'))):
        for (H,u),m in orbit(tuple(v)):
            g[H][k,c,j,u]+=P(list(map(Q,q)))*m
    orbit.cache_clear()
    ans=Counter();tags=Counter();keys=Counter()
    with gzip.GzipFile(results/'v20backfan_samegroup.jsonl.gz','wb',compresslevel=3,mtime=0)as f:
        for H,G in sorted(g.items()):
            A,E=H;rows=[]
            for (k,c,j,u),q in sorted(G.items()):
                if not q:continue
                m,n,w=packed(u,A,E)
                assert sum(n[3:])-sum(m)==k and w[-1]<=0
                ans[k,len(A),len(E)]+=1;tags[H]+=1
                rows.append([k,c,j,m,n,w,list(map(str,q.coeffs()))])
            if not rows:continue
            keys[len(A),len(E)]+=1
            f.write((json.dumps([A,E,rows],separators=(',',':'))+'\n').encode())
    print('rows',sum(ans.values()),ans,'groups',len(tags),keys,'max',tags.most_common(4),'sec',time.perf_counter()-t,flush=True)
def load(lo=0,hi=None):
    for i,buf in enumerate(gzip.open(results/'v20backfan_samegroup.jsonl.gz')):
        if i<lo:continue
        if hi!=None and i>=hi:break
        A,E,rows=json.loads(buf)
        yield i,tuple(A),tuple(E),[(k,c,j,tuple(m),tuple(n),tuple(w),q)for k,c,j,m,n,w,q in rows]
if __name__=='__main__':groups()
