"""Order-seven version of v20jetF_reduce with polynomial collection."""
from v20jetF_reduce import S,Q,ctx,Mat,lru_cache,defaultdict,add,decomp
from v20jetF13_simplify import collect
from v20jetF13 import clean,blank

def compact(D,level,seven=False):
    if level!=1:return clean(D)
    grouped={((key,i,p),g,k):v for (key,g,i,p,k),v in D.items() if v.coeffs()}
    short=collect(grouped,3)
    assert seven or all(p<0 or g%4==0 for (key,i,p),g,K in short)
    return {(key,g,i,p,K):v for ((key,i,p),g,K),v in short.items()}

def reduce_once(level,sys,T,seven=False):
    d=sys[0].rows
    M=[Mat([[int(v)for v in row] for row in u.tolist()])for u in sys]
    def blank():return S([])
    @lru_cache(None)
    def operator(i,n):
        W=M[i] if n<0 else sum(M,Mat(d,d))
        out=defaultdict(list)
        for j,H in enumerate(M):
            if i==j: continue
            L=H*Q(-1,n+1)
            V=[L]
            for _ in range(6):
                L=(W*L)*Q(-1,n+1)
                V.append(L)
            for r in range(d):
                for c in range(d):
                    p=[w[r,c] for w in V]
                    if any(p):out[r].append((j,c,S([0]+p)))
        return out
    @lru_cache(None)
    def rec(i,n,k):
        if n==-1:return {(i,k,(0,)*(7,3,0)[level]):S([1])}
        ans=defaultdict(blank)
        for j,y,q in operator(i,n)[k]:
            P=[0]*len(M)
            P[i]=n+1
            P[j]=-1
            for (l,r,g),w in decomp(level,tuple(P)).items():
                if (l,r)==(i,n):
                    assert n>=0 and w==1 and not any(g)
                    continue
                for (m,c,t),v in rec(l,r,y).items():ans[m,c,add(t,g)]+=q*w*v
        return {k:v for k,v in ans.items() if v.coeffs()}
    D=defaultdict(blank)
    for (key,row,K),v in T.items():
        n=(7,3,0)[level]
        for (i,p,g),w in decomp(level,K[n:]).items():
            D[key,row,i,p,add(K[:n],g)]+=w*v
    D=compact(D,level,seven)
    out=defaultdict(blank)
    for (key,row,i,p,H),v in D.items():
        if v.coeffs():
            for (j,z,K),w in rec(i,p,row).items():
                out[key,j*d+z,add(H,K)]+=v*w
    return {k:v for k,v in out.items() if v.coeffs()}


