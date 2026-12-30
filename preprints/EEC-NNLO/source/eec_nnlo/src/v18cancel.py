"""Remove spurious leading powers of soft and mixed rays as rational identities."""
from v18mixed import *
from multiprocessing import Pool
def simplify(rows,F):
    # Recursive sparse denominator accumulation. Divide only by known factors.
    rows={k:p for k,p in rows.items()if p}
    while len(rows)>1:
        acc=defaultdict(zero)
        for e,p in rows.items():
            a=list(e)
            for i in e:
                u,v=divmod(p,F[i])
                if not v:p=u;a.remove(i)
            acc[tuple(a)]+=p
        new={k:p for k,p in acc.items()if p}
        if len(new)<len(rows):
            rows=new;continue
        rows=new
        # Combine a pair sharing as many factors as possible
        pairs=list(rows)
        score=None
        for i,e in enumerate(pairs):
            for f in pairs[:i]:
                a,b=Counter(e),Counter(f)
                s=sum((a-b).values())+sum((b-a).values()),len(rows[e])+len(rows[f])
                if score is None or s<score:score=s;x,y=e,f
        a,b=Counter(x),Counter(y)
        P=rows.pop(x)*prod(F[v]for v in (b-a).elements())+rows.pop(y)*prod(F[v]for v in (a-b).elements())
        k=tuple(sorted((a|b).elements()))
        P+=rows.pop(k,zero())
        if P:rows[k]=P
    return sum(rows.values(),zero())
def verify(j):
    r=directions()[j];t=unsafe(r);B=den_lead(r)
    e,d=profile(r)
    K=sorted(set(i for (a,b),l in zip(edges,d)if l for i in (a,b)))
    U=[i for i in range(5)if i not in K]
    def g(i,j):return edges.index(tuple(sorted((i,j))))
    A=list(G);D=[]
    if K:
        # scaled cross edges have rank 1, use an arbitrary nonzero pivot
        for i in K[1:]:
            for k in U:
                A[g(i,k)]=G[g(i,U[0])]*G[g(K[0],k)]
                if k!=U[0]:D.append(g(i,k))
    F={};fac={}
    for m,p in B.items():
        q,T=p.compose(*A).factor();assert q==1
        for a,l in T:F[str(a)]=a
        fac[m]=tuple(str(a)for a,l in T for _ in range(l))
    rows=defaultdict(lambda:defaultdict(zero))
    for (c,k,f),p in t.items():
        E=tuple(sorted(v for m in f for v in fac[m]))
        v=p.compose(*A)
        rows[c,k,-1][E]+=v
        for i in D:
            rows[c,k,i][E]+=p.derivative(i).compose(*A)
            for m in f:
                if B[m].derivative(i):rows[c,k,i][tuple(sorted(E+fac[m]))]-=v
    bad=[]
    for key,W in rows.items():
        v=simplify(W,F)
        if v:bad.append((key,len(v)))
    print(j,len(rows),len(t),len(bad),bad[:2],flush=True)
    return dict(index=j,labels=len(t),tested=len(rows),failed=bad)
if __name__=='__main__':
    with Pool(3)as pool:A=pool.map(verify,[4,5,7,8,9,10])
    (root/'results/v18mixed.json').write_text(json.dumps(A,indent=1)+'\n')
    assert not any(x['failed']for x in A)
