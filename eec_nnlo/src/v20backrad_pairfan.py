"""Classify the genuine resonant two-dimensional faces in the RV rapidity variables."""
from v20rfseven_guard import install
if __name__=='__main__':install(870)
from v20backrad_fullfan import *
def fan(H,soft,col):
    m,P,D,V,U,S=geom(H,soft,col)
    eye=np.eye(len(P),dtype=np.int64)
    constraints=np.vstack([np.c_[p,np.tile(eye[i],(len(p),1))]for i,p in enumerate(P)]+[
        np.c_[np.array([U,S]),np.zeros((2,len(P)),dtype=np.int64)]])
    W=dd(constraints)
    R=W[np.any(W[:,:m],axis=1),:m]
    T=[R@p.T for p in P]
    A,C,B,F=[t.min(axis=1)for t in T[:4]]
    alpha=R@D-A-C
    assert alpha.min()>=0
    assert np.array_equal(W[np.any(W[:,:m],axis=1),m:],-np.stack([t.min(axis=1) for t in T],axis=1))
    charge=R@V+F-2*B-2*A-2*C-R@D
    r=np.flatnonzero((charge==0)&(alpha>0))
    support=[t[r]==t[r].min(axis=1,keepdims=True)for t in T]
    def match(inds):
        return all(np.any(np.all(z[list(inds)],axis=0))for z in support)
    rows=[]
    for ids in combinations(range(len(r)),2):
        if not match(ids):continue
        sel=r[list(ids)]
        M=R[sel,:]
        if rank(M.tolist())<2:continue
        eq=[a for a in (U,S)if not any(M@a)]
        for p,s in zip(P,support):
            a=p[np.all(s[list(ids)],axis=0)]
            eq.extend((a[1:]-a[0]).tolist())
        dim=m-rank(eq)
        if dim>2:
            others=np.all(R@np.array(eq).T==0,axis=1)
            for t,s in zip(T,support):
                ind=np.flatnonzero(np.all(s[list(ids)],axis=0))[0]
                others&=(t[:,ind]==t.min(1))
            assert np.any(others & (charge!=0)),(H,soft,col,M,R[others])
            rows.append(('large'+str(dim),M.tolist(),[]));continue

        U0=np.c_[np.zeros(2,dtype=np.int64),M[:,4:]]-B[sel,None]
        if (col and M[:,1].any())or M[:,3].any()or np.any(M[:,:3]<0)or rank(M[:,:3].tolist())<2:
            t='extra'
        elif np.all(M[:,:3].sum(axis=1)==1):t='simple'
        else:t='skew'
        rows.append((t,M.tolist(),U0.tolist()))
    return len(R),len(r),rows

def run():
    keys=sorted({H for e,M,R in getlines('RV')for H in permM(tuple(M))})
    T=Counter();ex=[];tm=time.monotonic()
    for i,H in enumerate(keys):
        for col,soft in product((0,1),(1,2)):
            n,k,rows=fan(H,soft,col)
            for a,b,c in rows:
                T[a]+=1
                if a in ('extra','skew'):ex.append((H,col,soft,a,b,c))
    print(T,ex[:3])
    (results/'v20backrad_pairfan.json').write_text(json.dumps(dict(chains=len(keys),counts=T,extra=ex))+'\n',encoding='utf8')
if __name__=='__main__':run()
