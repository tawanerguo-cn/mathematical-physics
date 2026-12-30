"""Exact collinear jet of the five-parton trace grouped by internal denominators."""
from v18ward import *
from flint import fmpq_mpoly_ctx
import sys
def chart(n):
    # Fix a rank-one reference by taking the first outside leg as coordinate.
    X=fmpq_mpoly_ctx.get(tuple(f'a{i}' for i in range(n))+tuple(f't{i}'for i in range(n+1,5))+tuple(f's{i}{j}' for i,j in edges if i>=n))
    a=X.gens();one=X.constant(1);z=X.constant(0)
    E=[z if j<n else a[i]*(one if j==n else a[j-1]) if i<n else a[4+sum(1 for u,v in edges if u>=n and (u,v)<(i,j))] for i,j in edges]
    D=[l for l,(i,j)in enumerate(edges)if i<n and j>n]
    return X,E,D
def restrict(h):
    n=h.bit_count();X,A,D=chart(n)
    t=labelled(h);R=defaultdict(lambda:defaultdict(zero));N=Counter()
    for (c,k,e),p in t.items():
        internal=tuple(x for x in e if x&h==x)
        if len(internal)<=n-1:continue
        if len(internal)>n:
            assert degree(p,h)>=len(internal)-n+1
            N['already_safe']+=1;continue
        if degree(p,h)>0:
            N['already_safe']+=1;continue
        hard=tuple(x for x in e if x&h!=x)
        R[c,k,internal][hard]+=p
        N['requiring_cancellation']+=1
    Z=X.constant(0)
    B={m:mass[m].compose(*A)for m in mass if m&h!=m and m.bit_count()>1}
    dep={m:[j for j in D if (1<<edges[j][0]|1<<edges[j][1])&m==(1<<edges[j][0]|1<<edges[j][1])] for m in B}
    factors={}
    for m,p in B.items():
        q,F=p.factor();assert q==1
        for v,r in F:factors[str(v)]=v
    fac={m:tuple(str(v)for v,r in p.factor()[1]for _ in range(r))for m,p in B.items()}
    def reduce(rows):
        rows={k:p for k,p in rows.items()if p}
        while rows:
            loop=False;acc=defaultdict(lambda:Z)
            for e,p in rows.items():
                a=list(e)
                for i in e:
                    u,v=divmod(p,factors[i])
                    if not v:
                        p=u;a.remove(i);loop=True
                acc[tuple(a)]+=p
            rows={k:p for k,p in acc.items()if p}
            if not loop:break
        if not rows:return Z
        N['common_denominator']+=1
        M=Counter()
        for e in rows:M|=Counter(e)
        return sum(p*prod(factors[i]**k for i,k in (M-Counter(e)).items())for e,p in rows.items())
    bad=[];counts=Counter()
    for (c,k,u),table in sorted(R.items()):
        rows={j:defaultdict(lambda:Z)for j in [-1]+D}
        for e,p in table.items():
            E=tuple(sorted(v for m in e for v in fac[m]))
            q=p.compose(*A)
            rows[-1][E]+=q
            for j in D:
                rows[j][E]+=p.derivative(j).compose(*A)
            for m in e:
                if q:
                    for j in dep[m]:rows[j][tuple(sorted(E+fac[m]))]-=q
        for j,W in rows.items():
            counts[c,j==-1]+=1
            v=reduce(W)
            if v:bad.append([c,k,u,j,len(v)])
    print(h,N,counts,'bad',len(bad),bad[:3],flush=True)
    return dict(cluster=n,count=dict(N),jets={str(k):v for k,v in counts.items()},failed=bad)
if __name__=='__main__':
    ans=[restrict(h)for h in (3,7,15)]
    assert not any(d['failed']for d in ans)
    (root/'results/v18cluster.json').write_text(json.dumps(ans,indent=1)+'\n')
