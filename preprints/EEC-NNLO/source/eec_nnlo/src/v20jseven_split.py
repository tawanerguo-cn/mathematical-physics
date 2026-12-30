"""Scalar compression BEFORE vector expansion in the penultimate ray."""
from collections import defaultdict
from flint import fmpq_poly as Poly
from v20rayform import Set,fkey,ring,Q

def split(A,L,R,report=False):
    j=L.order[1]
    K=Set(L.outconn)
    axis=K.lookup[fkey(ring().gens()[j])]
    pol=[]
    for f in K.keys:
        g=Poly()
        for m,c in f:g[m[j]]+=c
        assert g
        pol.append(g)
    def lift(k,lo):
        p=Poly([1])
        for g,a,b in zip(pol,k,lo):
            if a!=b:p*=g**(a-b)
        return p
    S=Set(L.D);left=S.lookup[fkey(ring().gens()[j])]
    groups=defaultdict(list)
    for k,v in A.items():
        d=list(k);d[left]=0
        groups[tuple(d)].append((k[left],v))
    # In each group only the power of the last variable differs.
    # Put all coefficients of each partial-fraction pole over a common
    # denominator while they are still scalars.
    terms=defaultdict(list)
    total=0
    for key,G in groups.items():
        block=defaultdict(list)
        for i,n,(c,p)in R.split(key):
            block[i,n].append((p,c))
        low=min(t for t,g in G)
        for h,B in block.items():
            total+=len(B)
            lo=tuple(map(min,zip(*(p for p,c in B))))
            if len(B)==1:poly=Poly([B[0][1]])
            else:
                poly=Poly()
                for p,c in B:poly+=lift(p,lo)*c
            if not poly:continue
            v=list(lo);v[axis]+=low
            terms[h].append((tuple(v),poly,G,low))
    if report:print('scalar split',L.n,len(groups),total,len(terms),flush=True)
    T=defaultdict(dict)
    for h,B in terms.items():
        lo=tuple(map(min,zip(*(p for p,*_ in B))))
        out={}
        for p,g,G,v0 in B:
            y=lift(p,lo)*g
            for d,c in enumerate(y.coeffs()):
                if c:
                    for m,V in G:
                        a=d+m-v0
                        if a in out:out[a]+=V*c
                        else:out[a]=V*c
        for t,v in out.items():
            if v:
                k=list(lo);k[axis]+=t
                T[h][tuple(k)]=v
    return T
