"""Exact mass and permutation identities; numerical test in sorted scales."""
from v20rfseven_guard import install
if __name__=='__main__':install(925)
from v20cm4_inv import *
from itertools import product,permutations
from math import pi
from pathlib import Path
import json
import numpy as np

def check_exact():
    count=0
    for e in product(range(4),repeat=6):
        if sum(e)>3:continue
        a=invariant(e)
        h=tuple(map(sum,zip(*(invariant(tuple(p+int(i==j)for j,p in enumerate(e)))for i in range(6)))))
        assert a==h and invariant(permuted(e,1,0))==a
        p,q,r,s,t,u=e
        assert a==invariant((p,r,q,t,s,u))
        count+=1
    assert invariant((0,)*6)==(Q(119,72),Q(-1))
    return count

def partial(e,n):
    t=Q(0)
    for w,a,b,P,V,R in summands(e):
        beta=lambda p,q:Q(factorial(p-1)*factorial(q-1),factorial(p+q-1))
        x=beta(P+1,R+1)*beta(V+1,P+R+2)
        for j in range(n):
            t+=6*w*x*beta(a+j+2,b+2)
            x*=Q((j+V+1)**2,(j+P+V+R+3)*(j+1))
    return t

def verify(qs):
    from v20cm4_chart import geom,grid,CHARTS
    from flint import ctx,arb
    ctx.dps=51
    out=[]
    lookup=[]
    def cv(x):return arb(int(x.numerator))/int(x.denominator)
    for e in qs:
        R,S=event(e)
        v=cv(R)+cv(S)*arb.pi()**2/6
        r,s=invariant(e)
        n=29
        gap=abs(cv(r-partial(e,n))+cv(s)*arb.pi()**2/6)
        assert gap<cv(tail(e,n))
        out.append(dict(e=e,r=str(R),zeta2=str(S),exact=float(v),pair_tail29=float(cv(tail(e,n))),
                        pair_gap29=float(gap),invariants=[str(r),str(s)]))
        orbit=set(tuple(e[E.index(tuple(sorted((p[i],p[j]))))]for i,j in E)for p in permutations(range(4)))
        lookup.append(list(orbit))
    for n in [5,9]:
        val=np.zeros(len(qs))
        for key in CHARTS:
            U,W=grid(key,n,n//2+2,[2.]*4)
            S,w,j=geom(key,U)
            for i,grp in enumerate(lookup):
                rr=sum(prod(s**l for l,s in zip(ex,S.T)if l) for ex in grp)/len(grp)
                val[i]+=6*W@(w*rr)
        for a,b in zip(out,val):
            a[str(n)]=b
            a['relerr'+str(n)]=abs(b/a['exact']-1)
    print([t['relerr9'] for t in out],flush=True)
    assert max(t['relerr9'] for t in out)<.002
    return out
def run():
    count=check_exact()
    e=[(0,)*6,(1,0,0,0,0,0),(2,0,0,0,0,0),(1,0,0,0,0,1),(1,1,0,0,1,0),(1,2,1,0,1,1)]
    out=verify(e)
    r={}
    for label in [('ld0','1','2','3'),('lc0','12','34'),('le1','1','2','3','4')]:
        r[str(label)]=list(map(str,scalar(label,2)))
    ans=dict(count=count,masses=out,rank_two_form_factors=r,
       scope='C-weighted polynomial moments. Scalar forms use coefficients of 1, zeta(2), zeta(2)^2. No common regulator, filter or rational amplitude. No total H4 bound.')
    path=Path(__file__).resolve().parents[1]/'results/v20cm4_inv.json'
    path.write_text(json.dumps(ans,indent=1,allow_nan=False)+'\n',encoding='utf8')
if __name__=='__main__':run()

