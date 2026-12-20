"""Order of intrinsic scaling faces via intersections of monomial incidence masks."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(910)
import gzip,time,json,sys
from functools import lru_cache
from collections import Counter
import numpy as np
from v16geom import supp
from v20sector import bits
from v20input import results
from v20backfan_raw import setup

class Faces:
    def __init__(self,V,P):
        blocks=[];polys=[];j=0
        for p in P:
            d=V@np.array(supp(p)).T
            blocks.append(d==d.min(1)[:,None])
            polys.append(((1<<d.shape[1])-1)<<j)
            j+=d.shape[1]
        self.A=[int.from_bytes(row,'little')for row in np.packbits(np.hstack(blocks),axis=1,bitorder='little')]
        self.all=(1<<j)-1
        self.polys=tuple(polys)
        self.closure=lru_cache(None)(self._close)
    def _close(self,X):
        if any(not X&q for q in self.polys):return -1
        return sum(1<<j for j,m in enumerate(self.A)if m&X==X)
    def degree(self,key):
        @lru_cache(None)
        def rec(mask,F):
            if mask==key:return 0
            h=0
            for j in bits(key&~mask):
                U=F&self.A[j]
                C=self.closure(U)
                if C&~key:continue
                h=max(h,1+rec(C,U))
            return h
        ans=rec(0,self.all)
        rec.cache_clear()
        return ans

def data(cut):
    return json.loads(gzip.decompress((results/f'v20backfan_raw_{cut}.json.gz').read_bytes()))

def audit(cut):
    t0=time.time()
    record=Counter();allrows=[];worst=Counter()
    for i,(e,M,V,w,s,a) in enumerate(data(cut)):
        V=np.array(V,dtype=np.int64)
        pos=[j for j,x in enumerate(w)if x>0]
        if not pos:continue
        P,_,_=setup(cut,e,M)
        C=Faces(V,P)
        slopes=sorted(set(s[j]//w[j]for j in pos if s[j]%w[j]==0))
        rows=[];cache={}
        for m in slopes:
            hit=[j for j in pos if s[j]==m*w[j]]
            for n in [-3,-2,-1,0,1,2,3,4,5,1000]:
                key=sum(1<<j for j in hit if a[j]<=w[j]*n)
                if not key:continue
                if key not in cache:cache[key]=C.degree(key)
                d=cache[key]
                record[n,m]=max(record[n,m],d)
                rows.append([n,m,d,list(bits(key))])
        for n in [-1,0,1,2,1000]:
            key=sum(1<<j for j,k in enumerate(w)if a[j]<=k*n)
            d=C.degree(key)
            worst[n]=max(worst[n],d)
        C.closure.cache_clear()
        allrows.append([i,rows])
        if (i+1)%150==0:print(cut,i+1,round(time.time()-t0,1),flush=True)
    print(cut,dict(sorted(record.items())),worst,flush=True)
    obj=dict(cut=cut,orders=sorted([m,n,h]for (n,m),h in record.items()),passive=worst,rows=allrows)
    (results/f'v20backfan_faces_{cut}.json').write_text(json.dumps(obj,separators=(',',':'))+'\n',encoding='utf8')
if __name__=='__main__':
    for cut in sys.argv[1:]or ['UV','RR','RV']:audit(cut)
