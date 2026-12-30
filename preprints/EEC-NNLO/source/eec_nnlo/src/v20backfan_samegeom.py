"""Common Gaussian fan for the same-side RR residue, including determinant source jets."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(875)
from v20backfan_samegroup import *
from v20backfan_faces import Faces,bits
from v20dd import fast_rays
from v16geom import ctx,supp,det
import numpy as np
from flint import fmpz_mat
from functools import lru_cache
from collections import defaultdict,Counter
from operator import add,sub
from itertools import chain
zero=(0,)*6
def build(A,E,src=False):
    n=2+len(A)
    X=ctx.get(tuple('x'+str(i)for i in range(n))+tuple('u'+str(i)for i in range(6))*src+('z',))
    g=X.gens();v=g[:3]
    y=g[3:n]+(X.constant(1),)
    edges0={e:sum((p for p,m in zip(y,A) if m&e==e),g[n+j]if src else X.constant(0)) for j,e in enumerate(edges)}
    def w(i,j):return edges0[(1<<i)+(1<<j)] if i!=j else 0
    L=range(1,4)
    M=[[(w(0,i)+sum(w(i,l)*b for l,b in zip(L,v))if i==j else 0)-w(i,j)*a for j,a in zip(L,v)]for i in L]
    Q0=det(M);P0=det([r+[1] for r in M]+[[-a for a in v]+[0]])
    return [Q0,P0]+[sum((u for i,u in enumerate(v,1) if m>>i&1),X.constant(m&1)) for m in (*E,15)]
def jet(A,E):
    n=2+len(A);L=[]
    for p in build(A,E,True):
        G=defaultdict(list)
        for m,w in p.terms():
            assert w>0 and w.q==1
            t=tuple(map(int,m[n:-1]))
            G[t].append((tuple(map(int,m[:n])),int(w)))
        L.append({k:(np.array([u for u,w in T],dtype=np.int64),tuple(w for u,w in T))for k,T in G.items()})
    return L

def base(k,n,w):
    return tuple(u+int(i<3)for i,u in enumerate(n[:-1])),(2-k,k-3)+w[:-1]+(w[-1]-k-1,)
def units(E):
    return (2,-3)+(0,)*len(E)+(-2,),(0,0)+(0,)*len(E)+(-1,)
def vdegs(A,E,L,V):
    B=np.stack([(V@J[zero][0].T).min(1)for J in L],axis=1)
    w,t=units(E)
    S=V[:,:3].sum(1)+B@w
    T=V[:,:3].sum(1)+B@t
    M={}
    for j,J in enumerate(L[:2]):
        for k,(p,c)in J.items():
            if k==zero:continue
            X=(V@p.T).min(1)-B[:,j]
            M[k]=np.minimum(M[k],X)if k in M else X
    @lru_cache(None)
    def dp(m):
        if m==zero:return np.zeros(len(V),dtype=np.int64)
        j=next(i for i,v in enumerate(m)if v)
        return np.minimum.reduce([dp(tuple(map(sub,m,h)))+z for h,z in M.items()if h[j]and all(u>=v for u,v in zip(m,h))])
    def valu(k,m,n,w):
        b,a=base(k,n,w)
        return V@b+B@a+dp(m)
    return B,S,T,valu
def cones(F,keys):
    # Reachable lower ideals of the true fan, indexed by ray mask.
    out={0:0};inc={0:F.all}
    for key in sorted(set(keys),key=lambda x:-x.bit_count()):
        if key in out:continue
        cache=set()
        def walk(mask):
            if mask in cache:return
            cache.add(mask)
            for j in bits(key&~mask):
                U=inc[mask]&F.A[j];C=F.closure(U)
                if C&~key:continue
                if C not in out:
                    out[C]=0;inc[C]=U
                walk(C)
        walk(0)
    # Rank equals longest strict inclusion chain.
    for mask in sorted(out,key=int.bit_count):
        D=out[mask]
        for j in bits(mask):
            if mask^(1<<j)in out:D=max(D,out[mask^(1<<j)]+1)
        if D<mask.bit_count():
            # Non-simplicial cone, or simplicial parent of a dependent face.
            D=max((v+1 for u,v in out.items()if u!=mask and u&mask==u),default=0)
        out[mask]=D
    del out[0]
    return out
def profile(i,A,E,rows,keep=0):
    P=build(A,E)
    try:V=fast_rays(P,mode=3)
    except ArithmeticError:V=fast_rays(P,mode=1)
    J=jet(A,E)
    B,S,T,fun=vdegs(A,E,J,V)
    H=defaultdict(list);zeroes=[]
    raw={}
    for j,(k,c,e,m,n,w,pol)in enumerate(rows):
        key=(k,m,n,w)
        if key not in raw:
            base0=fun(*key)
            mask=sum(1<<int(x)for x in np.flatnonzero(base0<=0))
            raw[key]=mask
        r=raw[key]
        if r.bit_count()>=keep:H[r].append(j)
    F=Faces(V,P)
    sets=cones(F,H)
    F.closure.cache_clear()
    out=[]
    for mask,d in sorted(sets.items()):
        if d<keep:continue
        R=list(bits(mask))
        assert fmpz_mat(V[R].tolist()).rank()==d
        ids=sorted(chain.from_iterable(q for m,q in H.items()if m&mask==mask))
        if len(R)>1:
            # Joint valuation may improve the separate tests.
            _,_,_,val=vdegs(A,E,J,V[R].sum(0,keepdims=True))
            ids=[j for j in ids if val(rows[j][0],*rows[j][3:6])[0]<=0]
        if not ids:continue
        out.append([d,R,ids])
        for x in R:
            if not S[x] and not T[x]:zeroes.append(x)
    return V,S,T,out,sorted(set(zeroes))
def run(lo=0,hi=None,keep=0):
    t=time.perf_counter();summary=Counter();nums=Counter();bad=Counter();maxdim=Counter();extra=[]
    dest=results/('v20backfan_samegeom%s.jsonl.gz'%(''if not lo and not hi else '_%d_%d'%(lo,hi)))
    with gzip.GzipFile(dest,'wb',compresslevel=3,mtime=0)as f:
        for i,A,E,rows in load(lo,hi):
            V,S,T,out,err=profile(i,A,E,rows,keep)
            for d,R,ids in out:
                ks=Counter(rows[j][0]for j in ids)
                for k,n in ks.items():
                    summary[k,d]+=1;nums[k,d]+=n
                    maxdim[k,len(A)]=max(maxdim[k,len(A)],d)
                if len(R)>d:extra.append([i,d,len(R)])
            for j in err:bad[tuple(map(int,V[j]))]+=1
            f.write((json.dumps([i,V.tolist(),S.tolist(),T.tolist(),out,err],separators=(',',':'))+'\n').encode())
            if (i+1)%35==0:print(i+1,summary,'bad',sum(bad.values()),round(time.perf_counter()-t,2),flush=True)
    print('sum',summary,'ids',nums,'dim',maxdim,'errors',bad.most_common(10),'nonsimp',len(extra),round(time.perf_counter()-t,2),flush=True)
if __name__=='__main__':run(*map(int,sys.argv[1:]))
