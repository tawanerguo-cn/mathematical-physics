"""Unbounded-in-N reference for the projective logarithmic reduction.

Input dictionary: v20rpair.rows(N, sel, col)[colour,sev]. Output: invariant
rational coefficients multiplying logarithmic forms, jet through b^4 after
factoring b^-6. This path stores no machine-width integer moments.
"""
from v20rpair_euler import *
from v20rpair import rows
from v20rpair_proj import small
from v20rvjet_ibp import addterm
from collections import defaultdict
from heapq import heappush,heappop
def signs(sev):
    w=[0]*(20 if sev else 16)
    w[1]=w[2]=2+sev
    if sev:w[16:19]=2,-1,-1
    else:w[4]=2
    w[8]=1;w[15]=-7
    return tuple(w)
@lru_cache(None)
def forms(sev):
    m=list(range(16))
    if sev:
        m=[(j&3)+(12 if j&4 else 0)+(16 if j&8 else 0)for j in m]+[4,8,11,9]
    return Mat([[(u>>i)&1 for u in m]for i in range(4+sev)])
@lru_cache(None)
def dual(sev,support):
    L=forms(sev)
    col=tuple(support)+tuple(j for j in range(L.ncols())if j not in support)
    V,e=Mat([[u[j]for j in col]for u in L.tolist()]).rref()
    assert e==L.nrows()
    inv=[col.index(j)for j in range(L.ncols())]
    return tuple(tuple(row[i]for i in inv)for row in V.tolist())
def transition(x,sev):
    neg=tuple(i for i,t in enumerate(x) if t<0)
    D=dual(sev,neg)
    for j,k in enumerate(neg):
        if j>=len(D) or any(w[k] for w in D[:j]):
            assert j and all(not w[k]for w in D[j:])
            for h,v in zip(neg[:j],D[:j]):
                if v[k]:yield h,k,v[k]
            return
    d=len(neg)
    for j,t0 in enumerate(x):
        if t0>0 and all(not w[j]for w in D[d:]):
            for h,w in zip(neg,D[:d]):
                if w[j]:yield h,j,w[j]
            return
    beta=signs(sev)
    for k,w in zip(neg,D):
        if x[k]>=-1:continue
        denom=Series([-x[k]-1,-beta[k]],prec=NQ)
        for j,v in enumerate(w):
            if v and j!=k and (x[j] or beta[j]):
                assert x[j]>=0
                yield k,j,(Series([x[j],beta[j]],prec=NQ)*v)/denom
        return
    assert d==4+sev and min(x)==-1 and max(x)==0
def project(W,sev):
    Q0=defaultdict(dict);H=[];simple={}
    def enter(x,t0,upper=None):
        if not t0.length():return
        rank=(-sum(max(u,0)for u in x),t0.valuation(),-sum(i*u for i,u in enumerate(x)))
        assert upper is None or rank>upper
        if rank not in Q0:heappush(H,rank)
        addterm(Q0[rank],x,t0)
    for e,v in W.items():
        q=list(e);q[2]=-4-sev-sum(q)
        # cv includes b^3, b^-sev chooses d=4,5.
        enter(tuple(q),cv(v/b**sev)*Series([0,0,0,1],prec=NQ))
    while H:
        rank=heappop(H)
        for x,t0 in Q0.pop(rank).items():
            if not t0.length():continue
            y=list(x)
            flag=False
            for p,q,v in transition(x,sev):
                flag=True
                y[p]+=1;y[q]-=1
                enter(tuple(y),t0*v,rank)
                y[p]-=1;y[q]+=1
            if not flag:
                y[2]=0
                addterm(simple,tuple(y),t0)
    return {m:v for m,v in simple.items()if v.length()}
def integrate(N,W,sev):
    from v20rpair_compact import encoded
    T=encoded(project(W,int(sev)))
    G=chain(sev)
    for e in G:
        op=Euler(e)
        with contextlib.redirect_stdout(None):T=op.run(T)
    x=small(sev).contract(T)
    return norm(N,sev,{j-3:q for j,q in x.items()if j>=-3})
def high(N,colour,selected=None):
    T=rows(N,sel=selected,col=colour)
    return {int(sev):integrate(N,W,sev)for (c,sev),W in T.items() if c==colour}
