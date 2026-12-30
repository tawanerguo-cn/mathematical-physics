"""Fixed-depth form of the projective recurrence.

A block collapses a complete first-hit expansion of a circuit, or it takes
all derivatives of one repeated pole in one multinomial sum.  The number
of blocks for b^-2 is bounded independently of N.
"""
from v20rpair_dlog import *
from itertools import product
from math import factorial,prod
def blocks(x,sev,available):
    neg=tuple(i for i,t in enumerate(x)if t<0)
    F=dual(sev,neg)
    for j,p in enumerate(neg):
        if j>=len(F) or any(w[p]for w in F[:j]):
            c={k:w[p]for k,w in zip(neg[:j],F)if w[p]}
            for i in c:
                rest=[k for k in c if k!=i]
                for v in product(*(range(-x[k])for k in rest)):
                    a=dict(zip(rest,v));a[i]=-x[i]
                    m=sum(a.values())
                    z=Q(factorial(m-1),factorial(a[i]-1)*prod(factorial(t)for t in v))
                    u=list(x)
                    for k,h in a.items():
                        if h:u[k]+=h;z*=c[k]**h
                    u[p]-=m
                    yield tuple(u),z,0
            return
    for i,w in zip(neg,F):
        if x[i]>=-1:continue
        m=-x[i]-1
        beta=signs(sev)
        J=[k for k,u in enumerate(w)if u and k!=i and (x[k] or beta[k])]
        unit=Series([1],prec=NQ)
        leading=unit
        for k in range(1,m+1):leading*=Series([k,-beta[i]],prec=NQ)
        leading=Series([factorial(m)],prec=NQ)/leading
        # The m-th Leibniz derivative with Pochhammer coefficients.
        D=[]
        for k in J:
            C=[unit]
            for h0 in range(m):
                t=C[-1]*Series([x[k]-h0,beta[k]],prec=NQ)*w[k]/(h0+1)
                if not t.length() or t.valuation()>available:break
                C.append(t)
            D.append(C)
        u=list(x);u[i]+=m
        def walk(j,left,w0,cost):
            if j==len(J):
                if not left:yield tuple(u),w0,cost
                return
            k=J[j]
            lo=max(0,left-sum(len(h)-1 for h in D[j+1:]))
            for l in range(lo,min(len(D[j]),left+1)):
                add=int(l>x[k])
                if cost+add>available:break
                u[k]=x[k]-l
                yield from walk(j+1,left-l,w0*D[j][l],cost+add)
            u[k]=x[k]
        yield from walk(0,m,leading,0)
        return
    assert min(x)==-1 and len(neg)==4+sev
def collapse(W,sev):
    active={};done={}
    largest=0
    for e,v in W.items():
        x=list(e);x[2]=-4-sev-sum(x)
        largest=max(largest,sum(t<0 for t in x))
        addterm(active,tuple(x),cv(v/b**sev)*Series([0,0,0,1],prec=NQ))
    d=0
    while active:
        # A truncated dead branch may end with fewer than d denominators.
        assert d<=3*(largest+4)-2
        nxt={}
        for x,y in active.items():
            if not y.length():continue
            if sum(t<0 for t in x)==4+sev and min(x)==-1 and max(x)==0:
                # A dependent square set still needs a circuit step.
                neg=tuple(i for i,t in enumerate(x)if t)
                d0=dual(sev,neg)
                if all(v[j]==1 and all(not v[k]for k in neg if k!=j) for j,v in zip(neg,d0)):
                    p=list(x);p[2]=0
                    addterm(done,tuple(p),y)
                    continue
            for z,v,cost in blocks(x,sev,NQ-1-y.valuation()):
                w=y*v
                assert not w.length() or w.valuation()>=y.valuation()+cost
                if w.length():addterm(nxt,z,w)
        active=nxt;d+=1
    return {k:t for k,t in done.items()if t.length()},d-1
