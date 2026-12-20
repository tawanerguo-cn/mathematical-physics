"""Independent unreduced rank-one Mellin fan at fixed spectator plus components."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(910)
import numpy as np
from itertools import combinations
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from v15kernel import det
from v20dd import fast_rays
from v20input import getlines,results
from v16geom import ctx,supp
from v18rv_geom import inventory,edges,mincost
import time,sys,gzip,json

def setup(cut,e,mu,sources=False):
    k=2+int(cut=='RR')
    es=tuple(combinations(range(k+2),2))
    m=sorted(set(e))
    N=k+len(m)+len(mu)
    X=ctx.get(tuple(f'v{i}' for i in range(N))+tuple(f's{i}' for i in range(len(es)))*sources+('z',))
    g=X.gens()
    I=range(2,k+2)
    v=g[:k];a=g[k:k+len(m)];t=g[k+len(m):N]
    W={}
    for j,(i,l) in enumerate(es):
        b=(1<<i)|(1<<l)
        W[i,l]=X.constant(1)+sum(u for u,h in zip(a,m) if h&b==b)+sum(t[r]*t[s]for r,s in combinations(range(len(t)),2) if (mu[r]^mu[s])&b==b)
        if sources:W[i,l]+=g[N+j]
    def w(i,j):return W[min(i,j),max(i,j)] if i!=j else 0
    C=w(0,1)+sum(w(1,i)*a for i,a in zip(I,v))
    M=[[(w(0,i)+sum(w(i,l)*b for l,b in zip(I,v)) if i==j else 0)-w(i,j)*a for j,a in zip(I,v)] for i in I]
    Q=det(M);P=det([r+[1] for r in M]+[[-a for a in v]+[0]])
    pp=[P,Q,C]+([sum(t)]if mu else [])
    return pp,N,W

def common(cut,e,mu):
    P,n,W=setup(cut,e,mu)
    try:V=fast_rays(P,mode=3)
    except ArithmeticError:V=fast_rays(P,mode=1)
    B=np.stack([(V@np.array(supp(p)).T).min(1)for p in P],axis=1)
    k=2+int(cut=='RR')
    w=B[:,0]-B[:,1]
    s=V[:,:k].sum(axis=1)-B@np.array([0,1,2]+([2] if mu else []))
    a=V@np.array([1]*k+[e.count(i)for i in sorted(set(e))]+[1]*len(mu))-B@np.array([0,1,3]+([4-len(mu)] if mu else []))-w
    return P,V,B,w,s,a,W

def costs(cut,e,mu,V,B):
    A,n,_=setup(cut,e,mu,True)
    jet={}
    for j,p in enumerate(A[:3]):
        g={}
        for row,q in p.terms():
            assert q>0
            groups=tuple(map(int,row[n:-1]))
            if any(groups):g.setdefault(groups,[]).append(tuple(map(int,row[:n])))
        for groups,G in g.items():
            h=(V@np.array(G,dtype=np.int64).T).min(1)-B[:,j]
            jet[groups]=np.minimum(jet[groups],h) if groups in jet else h
    return jet

def tree(jet,V,source):
    @lru_cache(None)
    def dp(m):
        if not any(m):return np.zeros(len(V),dtype=np.int64)
        return np.minimum.reduce([f+dp(tuple(x-y for x,y in zip(m,u)))for u,f in jet.items()if all(x>=y for x,y in zip(m,u))])
    ans=np.minimum.reduce([dp(tuple(map(int,r[2])))for r in source])
    dp.cache_clear()
    return ans

def loop(jet,V,B,e,M,groups):
    D=np.stack([jet[tuple(int(i==j)for i in range(6))]for j in range(6)])
    for u,f in jet.items():
        h=f-np.array(u)@D
        if min(h)<0:D[next(i for i,a in enumerate(u)if a)]+=np.minimum(0,h)
    for u,f in jet.items():assert min(f-np.array(u)@D)>=0
    U=V[:,-len(M):].T-B[:,3]
    worst=np.full(len(V),100000)
    for rows,p,rev in groups[tuple(e),tuple(M)]:
        W=U[::-1]if rev else U
        masks=[M[-1]^m for m in M[::-1]]if rev else M
        L=np.array([np.min([v for v,m in zip(W,masks)if m>>i&1],axis=0) if M[-1]>>i&1 else np.full(len(V),1000)for i in range(4)])
        H=np.array([D[edges.index(tuple(sorted((p[i],p[j]))))]for i,j in edges])
        G=np.array([mincost(i,D,L)for i in p])
        C=np.min([D[j]+L[i]+L[k]for j,(i,k)in enumerate(edges)],axis=0)
        mat=np.vstack([H,C,G,-2*B[:,3]])
        worst=np.minimum(worst,(rows@mat).min(0))
    return worst

def audit(cut,limit=0):
    start=time.time()
    h=Counter();examples={};out=[]
    groups=inventory()if cut=='RV' else None
    for j,raw in enumerate(getlines(cut)):
        e,M=raw[0],raw[1]if cut=='RV'else []
        P,V,B,w,s,a,W=common(cut,e,M)
        jets=costs(cut,e,M,V,B)
        a+=loop(jets,V,B,e,M,groups) if M else tree(jets,V,raw[-1])
        assert not np.any((w==0)&(s==0)&(a<=0)), (cut,j,V[(w==0)&(s==0)&(a<=0)])
        out.append([e,M,V.tolist(),w.tolist(),s.tolist(),a.tolist()])
        for i in np.flatnonzero(w>0):
            i=int(i);key=int(w[i]),int(s[i]),int(a[i])
            h[key]+=1
            examples.setdefault(key,[j,i,V[i].tolist(),B[i].tolist(),list(e),list(M)])
        if (j+1)%150==0:print(cut,j+1,round(time.time()-start,1),flush=True)
        if limit and j+1>=limit:break
    print(cut,j+1,len(h),sorted(h.items()),flush=True)
    if not limit:
        obj=dict(cut=cut,count=j+1,rays=[[*k,h[k],*examples[k]]for k in sorted(h)])
        (results/f'v20backfan_raw_{cut}.json').write_text(json.dumps(obj,indent=1)+'\n',encoding='utf8')
        (results/f'v20backfan_raw_{cut}.json.gz').write_bytes(gzip.compress(json.dumps(out,separators=(',',':')).encode(),mtime=0))

if __name__=='__main__':
    for cut in sys.argv[1:]or ['UV','RR','RV']:audit(cut)
