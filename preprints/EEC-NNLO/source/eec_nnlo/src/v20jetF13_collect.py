"""Rational vector collection in the two outer fraction variables."""
from v20rayform import *
from flint import fmpq_mpoly_ctx

def simplify(A,H,j=3):
    # Preserve the s powers until they have been decomposed.
    S=Set(H)
    K=[k for k,t in enumerate(S.keys)if not deg(t)[j]]
    R=fmpq_mpoly_ctx.get(('a','d','b','slot'))
    a,d,b,s=R.gens()
    def trans(f):
        assert all(not any(k[i]for i in range(12)if i not in (7,8))for k,v in f)
        return R.from_dict({(k[7],k[8],0,0):v for k,v in f})
    z=[trans(S.keys[i])for i in K]
    ia,id=z.index(a),z.index(d)
    @lru_cache(None)
    def prod0(L):
        out=R.constant(1)
        for p,n in zip(z,L):
            if n:out*=p**n
        return out
    D=defaultdict(list)
    for t,v in A.items():
        key=list(t)
        for i in K:key[i]=0
        D[tuple(key)].append((tuple(t[i]for i in K),v))
    B={}
    for g,items in D.items():
        if len(items)==1:
            l,v=items[0]
            y=list(g)
            for u,c in zip(K,l):y[u]=c
            B[tuple(y)]=v
            continue
        m=[min(x)for x in zip(*(t for t,v in items))]
        P=R.constant(0)
        for t,v in items:
            V=R.from_dict({(0,0,i,j):q for i,l in enumerate(v.tolist())for j,q in enumerate(l)if q})
            M=prod0(tuple(i-h for i,h in zip(t,m)))
            P+=M*V
        if not P:continue
        for k,f in enumerate(z):
            if k in (ia,id):continue
            while m[k]<0:
                W,r=divmod(P,f)
                if r:break
                P=W;m[k]+=1
        L=list(g)
        for u,c in zip(K,m):L[u]=c
        for (p,q,i,j0),coef in P.terms():
            W=L.copy();W[K[ia]]+=int(p);W[K[id]]+=int(q)
            key=tuple(W)
            if key not in B:B[key]=zero(v.nrows(),v.ncols())
            B[key][int(i),int(j0)]=coef
    return B
