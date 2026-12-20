"""Audit of 013715 using direct scalar five-line soft and collinear limits."""
from v20jpent_full import primitive,families
from v20ab_rrfan import refine,standard,det,dot
from itertools import product
from collections import Counter,defaultdict
from functools import lru_cache
from math import prod
from flint import fmpq as Q
# Bare factors X,Y,R,d_p,d_q,d_f,S,v,w,z,F.
def powers(k,j,near,h):
    n,l,m,i,y,t,v,w,z=k
    # j=omitted energy. near = collinear angle p,q,f.
    i+=1+int(j!=0);y+=int(j!=1);t+=1+int(j!=2)
    sh= -i-y-t-v-w-z
    e=[i+n+l,y+n+m,t+l+m,n-1,l,m-1,sh,v,w,z,-n-l-m]
    e[3+near]+=1
    g=[3,4,3,1,0,1,-8,0,0,0,-1]
    g[3+near]+=1-3*int(j==2-near)
    e[6]+=1
    if h==0:e[7]-=1
    else:
        e[2]-=1;g[2]+=1;g[7]-=1
    if h==2:
        for a,s in [(0,1),(1,1),(3,1),(10,-1)]:e[a]+=s;g[a]-=s
    return e,g
def support(leading,near):
    ids=[i for i in range(3)if i!=leading]
    axis=standard(3)
    z=(0,0,0)
    a=[axis[ids.index(i)]if i in ids else z for i in range(3)]
    d=[axis[-1]if i==near else z for i in range(3)]
    def add(*args):return tuple(map(sum,zip(*args)))
    B=[[v]for v in a+d]+[a]+[[a[j]for j in range(3)if j!=i]for i in range(3)]
    B.append([add(a[i],a[j],d[l])for l,(i,j)in enumerate(((0,1),(0,2),(1,2)))])
    return B
@lru_cache(None)
def cones(leading,near):
    B=support(leading,near)
    G=[standard(3)]
    for f in B[7:]:G=[q for M in G for q in refine(tuple(f),M)]
    out=[]
    for M in G:
        exp=[tuple(min(dot(p,v)for p in f)for f in B)for v in M]
        out.append((M,exp))
    return out
def groups(c,E,j):
    for k,v in primitive(c,E,j)[1].items():
        assert not v.v.degree()
        if v.u[0]:yield k,v.u[0]/v.v[0]
from flint import fmpq_mpoly_ctx
CA=fmpq_mpoly_ctx.get(tuple('x y r p q f'.split()))
x,y,r,p,q,f=CA.gens()
P=[x,y,r,p,q,f,x+y+r,y+r,x+r,x+y,x*y*p+x*r*q+y*r*f]
@lru_cache(None)
def common(j,h,c='FFF',only=None):
    D=defaultdict(Q)
    for z,E in families():
        if z==c and (only is None or only==E):
            for k,v in groups(z,E,j):D[k]+=v
    pw={}
    for k,v in D.items():
        if v:
            ex,g=powers(k,j,0,h);ex[3]-=1
            pw[tuple(ex)]=pw.get(tuple(ex),Q(0))+v
    if not pw:return None
    lo=tuple(map(min,zip(*pw)))
    R=sum((v*prod((p**(a-m)for p,a,m in zip(P,t,lo)),start=CA.constant(1))for t,v in pw.items()),CA.constant(0))
    return lo,R
import sympy as sp
t=sp.symbols('t')
def edgeval(exp,free,M,basis):
    return prod(sum(t**(dot(M[free],v)-min(dot(M[free],w)for w in B)) for v in B
                      if all(dot(m,v)==min(dot(m,w)for w in B)for i,m in enumerate(M)if i!=free))**k
                 for k,B in zip(exp,basis)if k)
def pure(j,only=None,c='FFF',verbose=False):
    assert c=='FFF' and j in (0,2),'Power-divergent sectors require a different calculation'
    total=defaultdict(int)
    for near,h,lead in product(range(3),repeat=3):
        inp=common(j,h,c,only)
        if inp is None:continue
        lo,R=inp
        if not R:continue
        lo=list(lo);lo[3+near]+=1
        B=support(lead,near)
        g=powers([0]*9,j,near,h)[1]
        for M,ex in cones(lead,near):
            xp=[tuple(dot(lo,v)+dot(m,v[:6])for v in ex)for m,w in R.terms()]
            val=[min(a)for a in zip(*xp)]
            if sum(a<=0 for a in val)<2:continue
            assert min(val)==0 and val.count(0)==2 and any(a[2] and v==0 for v,a in zip(val,M)),(val,M)
            k=val.index(max(val))
            terms=defaultdict(Q)
            for p0,(m,w)in zip(xp,R.terms()):
                if not any(v for i,v in enumerate(p0)if i!=k):terms[p0[k]]+=w
            N=sum(t**(pw-1)*sp.Rational(str(v))for pw,v in terms.items()if v)
            if N:
                den=2*prod(dot(g,ss)for i,ss in enumerate(ex)if i!=k)
                A=sp.factor(N*edgeval(lo,k,M,B))*sp.Rational(det(M),den)
                total[near,h]+=A
    Z=0
    for k,u in sorted(total.items()):
        v=sp.integrate(sp.factor(u),(t,0,1))
        if verbose:print(k,sp.factor(u),v)
        Z+=v
    return sp.simplify(Z)


if __name__=='__main__':
    from pathlib import Path
    import json
    rows={'_'.join(map(str,E)):{j:pure(j,E)for j in (0,2)}for c,E in families()if c=='FFF'}
    agg={j:pure(j,verbose=True)for j in (0,2)}
    assert agg=={0:sp.Rational(77,120),2:sp.Rational(-3,8)}
    assert all(sum(v[j]for v in rows.values())==agg[j]for j in agg)
    out=dict(scope='Independent leading A3_RV_b[-4] for the FFF five-line remainder only, detectors 12 and 01',groups=rows,total=agg)
    (Path(__file__).resolve().parents[1]/'results/v20jpent_auditpole.json').write_text(json.dumps(out,indent=1,default=str)+'\n',encoding='utf8')
