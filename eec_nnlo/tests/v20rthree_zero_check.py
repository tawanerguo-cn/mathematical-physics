"""Independent beta coefficients at fixed coordinates, a Gamma orbit and merged k."""
from collections import Counter,defaultdict
from math import prod
import sympy as sy
import v20rthree_zero as Z
from v20rthree_gamma import Gamma
from v20rthree_check import direct

Q=Z.Q


def beta_check(e,rows,dim):
    k=e.count(3)
    rem=Counter(t for t in e if t!=3)
    r=(Q(2,5),Q(3,2))
    R=1+sum(r)
    s=[Q(i+2,2*i+7) for i in range(len(rem))]
    u=[x*R for x in s]
    t=(*r,*u)
    p=(*t,*([1]*(11-len(t))),dim)
    factors,sums=Z.source(e,[(c,j,tuple(map(int,m)),a,b) for c,j,m,a,b in rows])
    q=Z.peel(factors,sums)
    A,B,D,U=(w(*p)for w in factors)
    assert U==R
    v=sum(co(dim)*prod(x**int(h) for x,h in zip(t,v) if h)/(A**a*B**b*D**d*R**h)
          for c,h,a,b,d,v,co in Z.rows_poly(q))
    v*=R**(4+2*dim)/(A**(2*dim)*B**(2*dim)*D**dim)
    v*=prod(x**(1+dim) for x in r)*prod(x**rem[i] for i,x in zip(sorted(rem),u))
    exact=direct(e,rows,k,dim,r,s)
    assert v==exact,(v,exact)
    return str(exact)


def gamma_check(key):
    record=Z.current(key)
    assert record and record["complete"]
    terms=[]
    total=defaultdict(Counter)
    for i,e,L in Z.E.data(Z.orbits()[key]["members"]):
        for c in sorted({x[0]for x in L}):
            d=Gamma(i,e,L,c).solve(e.count(3))
            terms.append(d)
            for j,q in d["b"].items():
                total[str(c)][j]+=sy.sympify(q)
    for c in set(record["b"])|set(total):
        a=record["b"].get(c,{})
        for j in set(a)|set(total[c]):
            assert sy.expand(total[c][j]-sy.sympify(a.get(j,"0")))==0,(c,j)
    return dict(key=key,terms=terms,record=record["b"])


def merge_check():
    plans=Z.orbits()
    mixed=[]
    for key,d in plans.items():
        full={e for e,p in d["members"].values()}
        if len(full)!=len({tuple(x for x in e if x!=3) for e in full}):
            mixed.append(key)
    assert sorted(mixed)==[0,1,2,7,11]
    raw,meta=Z.prepare([0])
    sub=defaultdict(list)
    for e,L in raw[0].items():
        rem=tuple(t for t in e if t!=3)
        sub[rem].append(e)
    rem,groups=next((r,g)for r,g in sub.items() if len(g)>1)
    exts={e:raw[0][e][:3] for e in groups}
    combined=Z.create_polys(exts)[rem]
    expected=defaultdict(lambda:Z.E.ring().constant(0))
    for e,L in exts.items():
        one=Z.create_polys({e:L})[rem]
        assert any(one.values())
        for k,v in one.items():
            expected[k]+=v
    assert expected==combined
    return dict(mixed=sorted(mixed),exts=list(exts),reduced=rem)


def run():
    tests=[]
    for i,e,L in Z.E.data([3,23,26,159]):
        k=e.count(3)
        # Access real traces with and without the 01 source.
        for j in range(k+1):
            first=next((t for t in L if int(t[2][0])==j),None)
            if first is None:
                continue
            test=dict(i=i,mu01=j,term=first,b=2,value=beta_check(e,[first],2))
            tests.append(test)
    assert len(tests)>=8 and all(t["value"]!="0" for t in tests)
    out=dict(beta=tests,merged=merge_check(),gamma=gamma_check(3))
    Z.save(Z.R.results/"v20rthree_zero_check.json",out)
    print("matched",len(tests),"jets",len(out["gamma"]["terms"]),"gamma sums",flush=True)


if __name__=="__main__":
    run()
