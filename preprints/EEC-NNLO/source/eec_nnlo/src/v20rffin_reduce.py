"""Compute ray partial fractions in the two or three remaining coordinates.

After fixing the homogeneous energy gauge to one, two extra polynomial
variables index rows and columns of a matrix. They never enter a product
of two vector numerators.
"""
from collections import defaultdict
from functools import lru_cache
from time import perf_counter
from flint import fmpq_mpoly_ctx
from v20rayform import zero,fkey,ring,plus,mul,power,Q


def direct(R):
    """Laurent coefficients at each finite root and the polynomial at infinity."""
    @lru_cache(None)
    def expand(i,j,d,k,inf):
        terms=[]
        c=1
        for n in range(k+1):
            if not c:break
            q,h=power(R.delta[i,j],n if inf else d-n)
            terms.append((n,(q*c,h)))
            c=c*(d-n)//(n+1)
        return terms
    @lru_cache(None)
    def frac(d):
        out=[]
        for i,v in enumerate((*d,sum(d))):
            inf=i==len(d)
            if inf:i=0
            k=v if inf else -1-v
            if k<0:continue
            group={(0,R.one[1]):Q(1)}
            for j,t in enumerate(d):
                if not t or i==j:continue
                y=defaultdict(Q)
                for u,(m,p)in expand(i,j,t,k,inf):
                    for (l,a),q in group.items():
                        if u+l<=k:y[u+l,plus(a,p)]+=m*q
                group=y
            out.extend((i,v-l if inf else v+l,(q,a))for(l,a),q in group.items()if q)
        return out
    return frac


def project(A,L,R,report=False):
    time0=perf_counter()
    axes=L.order[1:]
    K=R.y
    ix=[K.lookup[fkey(ring().gens()[j])]for j in axes]
    M=fmpq_mpoly_ctx.get(tuple('a'+str(j)for j in axes)+('row','col'))
    init=(0,)*len(axes)
    P=[]
    for f in K.keys:
        coef=defaultdict(int)
        for u,c in f:coef[tuple(u[j]for j in axes)+(0,0)]+=c
        h=M.from_dict(dict(coef))
        assert h
        P.append(h)
    @lru_cache(None)
    def power(i,n):return P[i]**n
    @lru_cache(128)
    def factor(key):
        res=M.constant(1)
        for i,n in enumerate(key):
            if n:res*=power(i,n)
        return res
    def combine(terms):
        lo=tuple(map(min,zip(*(t[0]for t in terms))))
        if len(terms)==1:
            return lo,terms[0][1]*terms[0][2]if len(terms[0])>2 else terms[0][1]
        stack={}
        for u,h,*scalar in terms:
            v=factor(tuple(a-b for a,b in zip(u,lo)))*h
            if scalar:v*=scalar[0]
            bit=0
            while bit in stack:
                v+=stack.pop(bit);bit+=1
            stack[bit]=v
        return lo,sum(stack.values(),M.constant(0))
    def cancel(lo,g):
        if not g:return lo,g
        lo=list(lo)
        for i,q in enumerate(P):
            if i in ix or len(q)<2:continue
            while lo[i]<0:
                h,r=divmod(g,q)
                if r:break
                g=h;lo[i]+=1
        return tuple(lo),g
    def collect(terms,scalar):
        lo=tuple(map(min,zip(*(t for t,h in terms))))
        bins=defaultdict(dict)
        for k,h in terms:
            exp=tuple(k[j]-lo[j]for j in ix)
            l=list(k)
            for j in ix:l[j]=lo[j]
            vals=bins[tuple(l)]
            if scalar:
                p=exp+(0,0)
                vals[p]=vals.get(p,0)+h
            else:
                for i,row in enumerate(h.tolist()):
                    for j,v in enumerate(row):
                        if not v:continue
                        p=exp+(i,j)
                        vals[p]=vals.get(p,0)+v
        return cancel(*combine([(l,M.from_dict(vals))for l,vals in bins.items()]))
    groups=defaultdict(list)
    nrow=next(iter(A.values())).nrows()
    for u,y in A.items():
        if not y:continue
        g=[0]*R.x.n
        for i in R.act:
            if i is not None:g[i]=u[i]
        h=[0]*K.n
        for i,j in R.hold:h[j]=u[i]
        groups[tuple(g)].append((tuple(h),y))
    U=defaultdict(list)
    total=0
    costs=[0.]*4
    for a,G in groups.items():
        now=perf_counter()
        lo,p=collect(G,False)
        costs[0]+=perf_counter()-now
        if not p:continue
        S=defaultdict(list)
        now=perf_counter()
        for i,n,(c,u)in R.split(a):
            S[i,n].append((u,c))
        costs[1]+=perf_counter()-now
        now=perf_counter()
        for key,q in S.items():
            l,b=collect(q,True)
            if b:U[key].append((plus(lo,l),p,b))
            total+=len(q)*len(G)
        costs[2]+=perf_counter()-now
    if report:print('numerators',len(groups),len(U),[round(q,2)for q in costs[:3]],flush=True)
    out=defaultdict(dict)
    now=perf_counter()
    for label in list(U):
        terms=U.pop(label)
        lo,g=cancel(*combine(terms))
        if not g:continue
        for mon,t in g.terms():
            u=list(lo)
            for i,e in zip(ix,mon):u[i]+=int(e)
            a=tuple(u)
            if a not in out[label]:out[label][a]=zero(nrow,L.n)
            out[label][a][int(mon[-2]),int(mon[-1])]=t
    factor.cache_clear();power.cache_clear()
    costs[3]=perf_counter()-now
    if report:print('fibre',len(axes),len(A),len(groups),total,sum(map(len,out.values())),
                    'sum',round(costs[3],2),'total',round(perf_counter()-time0,2),flush=True)
    return out
