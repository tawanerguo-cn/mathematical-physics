"""Exact J=2 all-h inclusive integrals. Angular tensor recursion with gamma factors absorbed."""
from cdrq5_laplace import PAIRS,ROOT,F,scalar,h,convert
from functools import lru_cache
from flint import fmpq_poly as Poly
from math import comb,prod
from itertools import product
from collections import Counter
import json,time,sys
H=Poly([0,1]);ONE=Poly([1]);ZERO=Poly([])
@lru_cache(None)
def poch(lo,hi):
    return prod((2*H+j for j in range(lo,hi)),start=ONE)
@lru_cache(None)
def sph(edges):
    if not edges:return ONE
    v=min(Counter(i for t in edges for i in t).items(),key=lambda x:x[1])[0]
    indices=[k for k,t in enumerate(edges) if v in t]
    n=len(indices)
    if n&1:return ZERO
    first=indices[0]
    j=sum(edges[first])-v
    total=ZERO
    for second in indices[1:]:
        k=sum(edges[second])-v
        rest=edges[:first]+edges[first+1:second]+edges[second+1:]
        if j!=k:total+=sph(tuple(sorted(rest+(tuple(sorted((j,k))),))))
        else:
            m=sum(j in t for t in edges)
            total+=poch(m-2,m)*sph(rest)
    return total*(2*H+n-2)

@lru_cache(None)
def degree(e):
    a=[0]*5
    for (i,j),m in zip(PAIRS,e):
        a[i]+=m;a[j]+=m
    return tuple(a)
@lru_cache(None)
def denominator(k):
    return prod(((5*H+j)*(4*H+j)*2 for j in range(k)),start=ONE)
@lru_cache(None)
def normalized(m):
    # denominator(10) times the scalar for this monomial.
    d=degree(m)
    s=ZERO
    for e in product(*(range(v+1) for v in m)):
        u=degree(e)
        if any(k%2 for k in u):continue
        edges=tuple(t for t,a in zip(PAIRS,e) for _ in range(a))
        y=sph(edges)*prod(poch(i,j) for i,j in zip(u,d))
        s+=y*((-1)**sum(e)*prod(comb(i,j) for i,j in zip(m,e)))
    assert s.degree()<=2*sum(m)
    return s*(denominator(10)//denominator(sum(m)))
def interp():
    return [prod(((2+2*H-j)/(k-j) for j in (4,5,6,7,8) if j!=k),start=ONE) for k in (4,5,6,7,8)]
def pack(q):
    p=denominator(10)
    g=p.gcd(q)
    p=p//g;q=q//g
    x=q.numer()*p.denom();y=p.numer()*q.denom()
    v=x.content().gcd(y.content())
    return dict(p=[int(t)//int(v) for t in x],q=[int(t)//int(v) for t in y])
def run(families):
    start=time.time()
    base=interp()
    total={};rows={};checks={};verified=0
    for family in families:
        tables=[]
        for D in [4,5,6,7,8,10]:
            d=json.loads((ROOT/f'build/cdrq5_j2_{family}_{D}.json').read_text())
            tables.append({k:{tuple(m):F(a,b) for m,a,b in v} for k,v in d.items()})
        for name in tables[0]:
            mats=[t[name] for t in tables]
            result=ZERO
            count=0
            for m in sorted(set().union(*mats)):
                y=sum((v.get(m,F(0))*t for t,v in zip(base,mats)),start=ZERO)
                assert y(4)==mats[-1].get(m,F(0))
                v=normalized(m)
                result+=v*y
                if (count in [0,37,136,803,1373]) and verified<20:
                    for a,b in [(1,1),(7,4)]:
                        from sympy import Rational
                        assert v(F(a,b))/denominator(10)(F(a,b))==convert(scalar(m).subs(h,Rational(a,b)))
                    verified+=1
                count+=1
            print(name,count,result(1)/denominator(10)(1),'elapsed',time.time()-start,flush=True)
            rows[name]=pack(result)
            checks[name]={str(2+2*t):str(result(t)/denominator(10)(t)) for t in (1,2,4)}
            k=name.split('_')[1]
            total[k]=total.get(k,ZERO)+result
    data=dict(h='(D-2)/2',unit='J=2 finite covariant denominator regulator, includes spin, symmetry and Born 1/4, phase volume and norm() omitted.',
              encoding='p,q ascending in h, empty p means zero',parts=rows,total={k:pack(v) for k,v in total.items()},
              values=checks,scalar_orbit_spot_checks=verified)
    if set(families)==set('iqsg'):
        data['total']['Fff']=dict(p=[],q=[1])
        (ROOT/'results/cdrq5_all_inc2.json').write_text(json.dumps(data,indent=1)+'\n')
if __name__=='__main__':run(sys.argv[1] if len(sys.argv)>1 else 'qsig')
