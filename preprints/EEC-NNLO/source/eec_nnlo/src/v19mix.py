"""Algebraic independence of the mixed radial ratio at full CDR, spin retained."""
from v18cancel import *
from flint import fmpq_mpoly_ctx
from math import comb
ctx=fmpq_mpoly_ctx.get(('a','x','k','p','y','d','q','w','v','f','t'))
a,x,k,p,y,d,q,w,v,f,t=ctx.gens()
Z=ctx.constant(0)
def gather():
    R=defaultdict(zero)
    for c,k0,e,P in blocks(False):
        for m,g in maps5:
            if not any(m[l]==28 for l in e):continue
            E=den(e,m)
            if sum(l in (12,17,18,20,24,28)for l in E)<3:continue
            R[c,k0,E]+=P.compose(*g)
    return {key:p for key,p in R.items() if p}
def trunc(P):
    return ctx.from_dict({e:v for e,v in P.terms() if e[-1]<=2})
def run():
    R=gather();print('input',len(R),flush=True)
    # w is the full rescaled 234 mass, t is the small parameter.
    vals=[a,x,k*x,t*t*p,y,k*y+t*d,t*t*q,t*t*(w-(1+k)*v-t*f),t*t*v,t*t*(k*v+t*f)]
    vals=tuple(vals)
    small=(12,17,18,20,24,28)
    den={m:mass[m].compose(*vals)//(t*t if m in small else 1) for m in mass if m.bit_count()>1}
    assert den[28]==w
    factors={};atoms={}
    for m,X in den.items():
        if m==28:continue
        z=X.subs({9+1:0,7:0})
        coef,F=z.factor()
        assert not z.is_zero()
        factors[m]=z
        atoms[m]=tuple([str(z)])
    rows=defaultdict(lambda:defaultdict(lambda:Z))
    for (c,k0,E),P in R.items():
        order=2*sum(l in small for l in E)-6
        m=E.count(28)
        # expand only terms with a pole in w through the required t degree
        P0=ctx.from_dict({e:b for e,b in P.compose(*vals).terms() if e[-1]<=order and e[7]<m})
        if not P0:continue
        Q={():P0}
        for l in E:
            if l==28:continue
            z=factors[l];b=z-den[l]
            U=defaultdict(lambda:Z)
            for ee,B in Q.items():
                ee=ee+(l,)
                while B:
                    U[tuple(sorted(ee))]+=B
                    if not b:break
                    B=ctx.from_dict({e:v0 for e,v0 in (B*b).terms()if e[-1]<=order and e[7]<m})
                    ee=ee+(l,)
            Q=U
        for ee,B in Q.items():
            for j in range(m):
                z=ctx.from_dict({tuple(0 if i in (10,7)else u for i,u in enumerate(e)):v0 for e,v0 in B.terms()if e[-1]==order and e[7]==j})
                if z:rows[c,k0,m-j][ee]+=z
    print('groups',len(rows),sum(len(g)for g in rows.values()),flush=True)
    tests=[]
    for key,W in sorted(rows.items()):
        # common denominator
        common=Counter()
        for E in W:common|=Counter(E)
        P=sum((z*prod(factors[l]for l in (common-Counter(E)).elements())for E,z in W.items()),Z)
        print(key,len(W),len(P),flush=True)
        tests.append([key,len(W),len(P)])
    assert all(n==0 for _,_,n in tests)
    (root/'results/v19mix.json').write_text(json.dumps(dict(rows=len(R),tests=tests),indent=1)+'\n')
if __name__=='__main__':run()
