"""Backward Mellin resonance audit. See derivations/v20backfan.md."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(910)
import gzip,json,sys,time
from functools import lru_cache
from collections import Counter
import numpy as np
from v20sector import Pull,full,bits
from v20mfan import getlines,results,base,info

def rows(cut):
    degrees=json.loads(gzip.decompress((results/f'v20degrees_mellin_{cut}.json.gz').read_bytes()))
    for j,((e,M,r),(L,S)) in enumerate(zip(getlines('M'+cut),degrees,strict=True)):
        V=np.array(r,dtype=np.int64)
        p=base(cut,e,M)
        B,S0,w=info(cut,V,e,M,p)
        assert S0.tolist()==S
        yield j,e,M,V,np.array(L),S0,w,p

def maxface(t,key):
    """Largest face with all rays in key. Pull non-key vertices first."""
    @lru_cache(None)
    def recur(m,d):
        n=(m&key).bit_count()
        if n<2 or m.bit_count()==d:return n
        a=m&~key
        if not a:return d
        pivot=a&-a
        X=full((m&x for x in t.tests if not x&pivot),d-1)
        assert X
        return max(recur(x,d-1)for x in X)
    h=max(recur(m,t.n) for m in t.maximal)
    recur.cache_clear()
    return h

def job(cut,pull=False):
    from v20backfan_faces import Faces
    start=time.time()
    neg=Counter();parity=Counter();rep=Counter();bounds={};samples={}
    qmax=5
    for j,e,M,V,L,S,w,p in rows(cut):
        idx=list(map(int,np.flatnonzero(w<0)))
        if not idx:continue
        z=Counter()
        for i in idx:
            d=int(-w[i])
            assert S[i]%d==L[i]%d==0
            n,m=int(L[i]//d),int(S[i]//d)
            neg[m,n]+=1
            parity[d]+=1
            if d==2:
                assert M and all(v%2==0 for v in V[i,:-len(M)]) and all(v%2==1 for v in V[i,-len(M):])
            else:assert d==1
            z[m,n]|=1<<i
            samples.setdefault((m,n),[j,i,list(e),list(M),V[i].tolist()])
        t=Pull(V,p) if pull else Faces(V,p)
        order=(lambda k:maxface(t,k)) if pull else t.degree
        keys=Counter()
        ref=Counter()
        passive=sum(1<<int(i) for i in np.flatnonzero((w==0)&(L<=0)))
        for (m,n),mask in sorted(z.items(),key=lambda kv:kv[0][1]):
            keys[m]|=mask
            ref[n]|=mask
        for m in keys:
            mask=0
            for n in sorted(k for a,k in z if a==m):
                mask|=z[m,n]
                h=order(mask)
                rep[m,n,h]+=1
                for q in range(n,qmax+1):
                    a=bounds.setdefault((m,q),[0,-1])
                    if a[0]<h:a[:]=h,j
        mask=passive
        for n in sorted(ref):
            mask|=ref[n]
            h=order(mask)
            for q in range(n,qmax+1):
                a=bounds.setdefault((0,q),[0,-1])
                if a[0]<h:a[:]=h,j
        if pull:t.mesh.cache_clear();t.size.cache_clear()
        else:t.closure.cache_clear()
        if (j+1)%150==0:print(cut,j+1,round(time.time()-start,2),flush=True)
    print(cut,parity,flush=True)
    for m in sorted(set(m for m,q in bounds)):
        print(m,[(n,bounds[m,n])for a,n in sorted(bounds)if a==m],flush=True)
    out=dict(cut=cut,negative_rays=sum(neg.values()),neg_w=sorted(parity.items()),
             rays=[[m,n,neg[m,n],*samples[m,n]]for m,n in sorted(neg)],
             orders=[[m,n,*bounds[m,n]]for m,n in sorted(bounds)],
             families_at_threshold=[[m,n,h,count]for (m,n,h),count in sorted(rep.items())])
    path=results/f'v20backfan_{cut}.json'
    if path.exists() and '--refresh' not in sys.argv:
        assert json.loads(path.read_text(encoding='utf8'))==json.loads(json.dumps(out))
    else:path.write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
    return out
if __name__=='__main__':
    for cut in [x for x in sys.argv[1:] if not x.startswith('--')] or ['UV','RR','RV']:job(cut,'--pull' in sys.argv)
