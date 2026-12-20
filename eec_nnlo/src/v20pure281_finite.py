"""Evaluate the same rational IBP reduction at a fixed nonzero rational b."""
from v20rayform import Mat,Reduction,Q,zero,plus,power,eye
from v20jthirteen_fast import acc1,scale,canonical
from collections import defaultdict
from functools import lru_cache


def fixed(tab,L,b,show=False):
    assert not L.r1
    R=Reduction(L,1)
    jobs=defaultdict(dict)
    out={}
    Z=zero(L.n,L.E.ncols())
    I=eye(L.n)
    for v,M in tab.items():
        for i,n,(c,r)in R.split(v):
            acc1(jobs[i,n],r,M*c)

    @lru_cache(None)
    def ends(d,r):
        if r>=L.r0:
            return {}
        if not d:
            return {R.one[1]:(L.left*b)**r*R.H0}
        G={k:-v for k,v in ends(d,r+1).items()}
        for j in range(1,L.s):
            for k in range(1,d+1):
                c,h=power(R.delta[j,0],-k)
                for v,M in ends(d-k,r).items():
                    acc1(G,plus(h,v),-(L.M[j]*M)*(b*c))
        T=(I*d-L.left*b).inv()
        return {k:T*v for k,v in G.items()if v}

    while any(n!=-1 for i,n in jobs):
        i,n=max(jobs,key=lambda z:abs(z[1]+1))
        m=n+1
        inv=(I*m+(L.right if n>=0 else L.M[i])*b).inv()*b
        rel=[]
        for j,F in enumerate(L.M):
            if i==j or not F:continue
            d=[0]*L.s
            d[i]=m
            d[j]=-1
            for a,t,(c,r)in R.frac(tuple(d)):
                if (a,t)==(i,n):
                    assert n>=0 and c==1
                    continue
                rel.append((a,t,r,-F*c))
        if i:
            assert n<-1
            c,r=power(R.delta[0,i],m)
            edge={r:R.H0*c}
        else:
            edge=ends(-m,0) if n<0 else {}
        for h,Y in jobs.pop((i,n)).items():
            if not Y:continue
            G=Y*inv
            for r,M in edge.items():
                acc1(out,plus(h,r),-G*M)
            for a,t,r,M in rel:
                acc1(jobs[a,t],plus(h,r),G*M)
    for (i,n),group in jobs.items():
        for h,Y in group.items():
            if Y:acc1(out,h,Y*R.E[i])
    R.frac.cache_clear()
    return {k:v for k,v in out.items()if v}
