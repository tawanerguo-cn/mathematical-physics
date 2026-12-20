"""Combine equivalent rational vector coefficients before building dense matrices."""
from v20rayform import *
from flint import fmpq_mpoly_ctx

def compress(A,L,verb=True):
    m,n=next(iter(A.values())).nrows(),L.n
    R=Reduction(L,m-1)
    H=R.y.keys
    active=set(L.keys)
    groups=defaultdict(list)
    for k,v in A.items():
        g=tuple(t if f in active else 0 for f,t in zip(R.x.keys,k))
        h=[0]*len(H)
        for i,j in R.hold:h[j]=k[i]
        groups[g].append((tuple(h),v))
    axes=tuple(i for i in range(12)if any(deg(k)[i]for k in H))
    F=fmpq_mpoly_ctx.get(tuple('g'+str(j)for j in axes)+('b','p'))
    def trans(k):
        return F.from_dict({tuple(p[i]for i in axes)+(0,0):c for p,c in k})
    base=[trans(k)for k in H]
    ix=[base.index(x)for x in F.gens()[:-2]]
    @lru_cache(None)
    def fact(k):
        P=F.constant(1)
        for f,q in zip(base,k):
            if q:P*=f**q
        return P
    def embed(v):
        return F.from_dict({(0,)*len(axes)+(i,j):q for i,r in enumerate(v.tolist())for j,q in enumerate(r)if q})
    def combine(T):
        K=[min(q)for q in zip(*(k for k,v in T))]
        def horner(T,axes):
            if len(T)==1:
                u,z=T[0]
                return z*fact(tuple((m-K[j])if j in axes else 0 for j,m in enumerate(u)))
            if not axes:
                U=[v for _,v in T]
                while len(U)>1:
                    U=[x+y for x,y in zip(U[::2],U[1::2])]+(U[-1:] if len(U)%2 else [])
                return U[0]
            i=min(axes,key=lambda a:len(set(k[a]for k,v in T)))
            groups=defaultdict(list)
            for k,v in T:groups[k[i]].append((k,v))
            P=F.constant(0);start=max(groups)+1
            for n in sorted(groups,reverse=True):
                P=P*base[i]**(start-n)+horner(groups[n],axes-{i})
                start=n
            return P*base[i]**(start-K[i])
        P=horner(T,set(range(len(K))))
        if P:
            for i,Q0 in enumerate(base):
                if i in ix:continue
                while K[i]<0:
                    V,W=divmod(P,Q0)
                    if W:break
                    K[i]+=1;P=V
        return tuple(K),P
    U=defaultdict(list)
    for g,T in groups.items():
        K,P=combine([(k,embed(v))for k,v in T])
        if not P:continue
        alts=defaultdict(list)
        for i,l,(c,t) in R.split(g):
            alts[i,l].append((t,c))
        for u,V in alts.items():
            g0=tuple(min(t)for t in zip(*(t for t,c in V)))
            c0=sum((fact(tuple(i-j for i,j in zip(t,g0)))*c for t,c in V),F.constant(0))
            if c0:U[u].append((plus(K,g0),P,c0))
    if verb:print('combined poles',len(groups),len(U),flush=True)
    V={}
    for (i,l),T in U.items():
        # Build the polynomial only for this one residue; many terms have
        # exactly the same vector polynomial and shifted monomial exponent.
        K,P=combine([(k,p*c if c!=1 else p)for k,p,c in T])
        if verb:print('residue',i,l,len(T),len(P),flush=True)
        if not P:continue
        # R.split uses monic s-poles; restore the polynomial f_i power.
        y,t=power(R.powers[i],-l)
        h=list(plus(K,t))
        row=[0]*len(R.x.keys)
        row[R.act[i]]=l
        for p,q in R.hold:row[p]=h[q]
        assert all(c==0 or H[j]in R.x.lookup for j,c in enumerate(h))
        xyz=[R.x.lookup[H[p]]for p in ix]
        for (*ex,r,j),c in P.terms():
            e=row[:]
            for k,u in zip(xyz,ex):e[k]+=int(u)
            e=tuple(e)
            if e not in V:V[e]=zero(m,n)
            V[e][int(r),int(j)]=c*y
    if verb:print('packed',len(V),flush=True)
    return V
