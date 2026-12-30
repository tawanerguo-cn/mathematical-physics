from v16all import *
from itertools import chain
from math import gcd
def maximal(V,P):
    n=V.shape[1];rows=[(1<<len(V))-1]
    adj=[]
    for p in P:
        A=np.array(supp(p))
        val=V@A.T
        face=(val==val.min(1)[:,None])
        masks={sum(1<<int(i)for i in np.where(t)[0])for t in face.T}
        rows=set(i&j for i in rows for j in masks if (i&j).bit_count()>=n)
        # rank is used only as a fast filter on the small integer rays
        L=list(rows)
        B=np.array([[int(x>>k&1)for k in range(len(V))]for x in L])
        ok=np.linalg.matrix_rank((B[:,:,None]*V).transpose(0,2,1)@V)==n
        rows=[i for i,b in zip(L,ok) if b]
    return rows
def subdiv(V,P):
    rows=maximal(V,P)
    n=V.shape[1];rays=range(len(V))
    lookup=[(V@np.array(supp(p)).T)for p in P]
    lookup=[v-v.min(1)[:,None] for v in lookup]
    @lru_cache(None)
    def triang(M,d):
        if M.bit_count()==d:return [tuple(i for i in rays if M>>i&1)]
        ids=[i for i in rays if M>>i&1]
        # supporting half-spaces evaluated on the cone. Primitive facets by maximal zero set.
        other=[]
        for a in lookup:
            for t in a[ids].T:
                if not t[0]:continue
                f=sum(1<<j for j,v in zip(ids,t) if not v)
                if f.bit_count()>=d-1 and not any(f&b==f for b in other):
                    other=[g for g in other if (f&g)!=g]+[f]
        assert other
        return [(ids[0],)+x for b in other for x in triang(b,d-1)]
    return np.array([c for m in rows for c in triang(m,n)])
def run(d):
    V=np.array(d['rays']);P=factors(d['masks'],False)
    R=subdiv(V,P)
    dets=np.rint(abs(np.linalg.det(V[R]))).astype(int)
    assert min(dets)>0
    n=V.shape[1]
    # face incidence check
    F=np.sort(R,axis=1)
    faces=np.concatenate([np.delete(F,i,axis=1)for i in range(n)])
    counts=np.unique(faces,axis=0,return_counts=True)[1]
    assert counts.min()==counts.max()==2
    X=np.array(d['lower'])
    return len(R),int(max(dets)),int((X[R]<=0).sum(1).max()),R.tolist()
if __name__=='__main__':
    A=json.load(open(root/'results/v16all.json'));start=time.time()
    import gzip
    with Pool(5) as pool,gzip.open(root/'build/fans16.gz','wt')as f:
        L=[]
        for i,(a,b,c,r)in enumerate(pool.imap(run,A)):
            f.write(json.dumps(r)+'\n')
            L.append([a,b,c])
            if i%20==0:print(i,a,b,c,time.time()-start,flush=True)
    print(sum(x[0]for x in L),np.max(L,axis=0),Counter(x[2]for x in L))
