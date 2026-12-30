"""Collect in the independent polynomial variables before partial fractions."""
from v20jetF13 import S,ctx,defaultdict,lru_cache,clean,blank
from flint import fmpq_mpoly_ctx as Ring
from math import prod

def collect(T,level):
    R=Ring.get(('q','B','b'))
    q,B,b=R.gens()
    basis=(q,q-1,q+1,B,B+1,B+q,B+q**2)[:level]
    index={0:0,1:3}
    @lru_cache(None)
    def terms(K):
        return prod((f**k for f,k in zip(basis,K)if k),start=R.constant(1))
    @lru_cache(None)
    def coef(V):
        return R.from_dict({(0,0,i):c for i,c in enumerate(V)if c})
    groups=defaultdict(list)
    for (key,row,K),v in T.items():
        groups[key,row].append((K,tuple(v.coeffs())))
    out=defaultdict(blank)
    for (key,row),P in groups.items():
        m=[min(u) for u in zip(*(K for K,_ in P))]
        M=sum((terms(tuple(i-j for i,j in zip(K,m)))*coef(V) for K,V in P),R.constant(0))
        if not M:continue
        for i,k in enumerate(m):
            if i in index.values():continue
            while m[i]<0:
                u,v=divmod(M,basis[i])
                if v:break
                M=u
                m[i]+=1
        D=defaultdict(lambda:[0]*ctx.cap)
        for (a,c,j),w in M.terms():
            U=m.copy()
            U[0]+=int(a)
            if level>3:U[3]+=int(c)
            D[tuple(U)][int(j)]=w
        for U,v in D.items():out[key,row,U]=S(v)
    return clean(out)
