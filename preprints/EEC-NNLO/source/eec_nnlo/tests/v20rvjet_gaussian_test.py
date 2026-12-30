"""Verify the scalar table with the closed Gaussian generating function.

All six invariants, the alpha/tau parameters, D and the contraction counter
are indeterminates.  There is no Taylor truncation in b or numerical sample.
"""
from collections import defaultdict,Counter
from math import factorial as fac,prod
from itertools import combinations
from functools import lru_cache
from flint import fmpq as Q, fmpq_poly as Poly, fmpq_mpoly_ctx as Ctx
from v20rvjet_scalar import rows, get, results
import json

edges=tuple(combinations(range(4),2))
C=Ctx.get(('s01','s02','s03','s12','s13','s23','a0','a1','a2','a3','a4','d','w'))
one=C.constant(1)
zero=C.constant(0)
*g,d,w=C.gens()
s=g[:6]
a=g[6:]
@lru_cache(None)
def means(N):
    L=[sum((a[m]for m,h in enumerate(N)if h<8 and (h>>i)&1),zero)for i in range(3)]
    L.append(sum((a[m]for m,h in enumerate(N)if h>=8),zero))
    U=sum(t*L[i]*L[j]for t,(i,j)in zip(s,edges))
    V=[-sum(t*L[i+j-k]for t,(i,j)in zip(s,edges)if k in (i,j))for k in range(4)]
    return U,V

def pairings(m,j=0):
    if j==len(edges):
        yield 0,m,one
        return
    i,k=edges[j]
    for r in range(min(m[i],m[k])+1):
        h=list(m);h[i]-=r;h[k]-=r
        for t,n,v in pairings(tuple(h),j+1):yield t+r,n,v*s[j]**r*Q(1,fac(r))

@lru_cache(None)
def wick(N,u,m):
    U,V=means(N)
    part=zero
    for count,left,cross in pairings(m):
        v=cross*prod(x**l*Q(1,fac(l))for x,l in zip(V,left))
        for i in range(u+1):
            r=u-i
            coef=prod(d*Q(1,2)+sum(left)+count+i+j for j in range(r))
            part+=v*U**i*coef*w**(r+count)*Q(1,fac(i)*fac(r))
    return part*fac(u)*prod(map(fac,m))

def families(E,N,raw):
    n=sum(t<8 for t in N)
    poly=defaultdict(dict)
    for e,coeff in raw:
        idx=tuple(e[6:11]);k=tuple(e[:6])+(0,)*5+(e[-1],0)
        assert k not in poly[idx]
        poly[idx][k]=Q(coeff)
    W=sum((C.from_dict(terms)*wick(N,u,tuple(m))for (u,*m),terms in poly.items()),zero)
    count=Counter(E)
    assert not set(count)-{3,5,6,7,9,10,11,12,13,14}
    Z=tuple(count[h]for h in (14,13,11))
    for e,c in W.terms():
        h=tuple(int(v)for v in e)
        assert not any(h[6+len(N):11])
        nu=h[6:6+n];eta=h[6+n:6+len(N)]
        core=tuple(h[i]-count[t]for i,t in zip((0,1,3),(3,5,6)))
        X=tuple(h[i]-count[t]for i,t in zip((2,4,5),(9,10,12)))
        A=n-2-h[-1]-sum(eta)
        yield (core,count[7],X,Z,A,nu,eta),h[-2],c*prod(map(fac,eta))

def check():
    S=defaultdict(Poly)
    hist=Counter();nt=0
    for c,E,N,raw in rows():
        nt+=len(raw);hist[c]+=1
        for key,k,v in families(E,N,raw):S[c,N,key]+=Poly([0]*k+[v])
    assert nt==167643 and sum(hist.values())==624
    deg=Counter()
    for c,N,key,p in get():
        assert p==S.pop((c,N,key)),(c,N,key,p)
        deg[p.degree()]+=1
    assert not any(S.values())and sum(deg.values())==53998
    print('Closed Gaussian moments agree exactly in all variables:',dict(hist),nt,dict(deg))
    return dict(families_by_color=dict(hist),input_monomials=nt,scalar_entries=sum(deg.values()),
                degree_histogram=dict(sorted(deg.items())),unmatched=0)
if __name__=='__main__':
    out=check()
    (results/'v20rvjet_gaussian_audit.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf8')

