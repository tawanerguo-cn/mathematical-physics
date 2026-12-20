"""Independent u3 integrations and gauge / auxiliary-mass checks on real RR groups."""
from collections import defaultdict,Counter
from math import factorial,prod,comb
from functools import lru_cache
import json

import v20rthree as R
import v20mellin as M

Q=R.Q
E=R.E


def beta(i,j):
    assert i>0 and j>0
    return Q(factorial(i-1)*factorial(j-1),factorial(i+j-1))


def direct(ext,rows,n,dim,r,s):
    """Differentiate first in the original variables. Set U=x*v3 and then
    extract x^n from each jet separately before doing its U integral.
    Remaining positive variables are held fixed, so integer b is admissible.
    """
    fam=M.specialize(M.Family("RR",ext,rows))
    k=ext.count(3)
    assert sorted(set(ext))[0]==3
    h=1+dim
    eta=3+2*dim
    m=[*r,1,1,*s,1]
    @lru_cache(None)
    def jet(j,g):
        p=defaultdict(Q)
        for w,v in fam.s[j][g].terms():
            a,b=int(w[2]-w[3]),int(w[3])
            assert a>=0
            p[a,b]+=v*prod(x**int(z) for x,z in zip(m,w) if z)
        return dict(p)
    D=jet(2,fam.zero)[0,0]
    K=jet(3,fam.zero)
    J,A,B=K[0,0],K[0,1],K.get((1,0),0)
    total=Q(0)
    for c,j,l,p,coef,base,_,factors in fam.expanded():
        if l>2+dim:
            continue
        f={(0,0):Q(1)}
        for kind,g in factors:
            g0=defaultdict(Q)
            for (i,u),y in f.items():
                for (a,b),val in jet(kind,g).items():
                    if i+a<=n:
                        g0[i+a,u+b]+=y*val
            f=g0
        pref=coef*dim**j*prod(2+dim-i for i in range(l))
        pref*=prod(-eta-i for i in range(p))*D**(2+dim-l)
        for (i,u),y in f.items():
            N=n-i
            if N and not B:
                continue
            deg=eta+p+N
            q=k+u
            total+=pref*y*(-1)**N*comb(deg-1,N)*B**N*J**(q-deg)*A**(-q)*beta(q,deg-q)
    return total*prod(x**h for x in r)*prod(x**j for x,j in zip(s,fam.counts[1:]))/(1+sum(r))**(1+3*dim)


def compare(ext,rows,n,dim):
    # Positive nonsingular rational values in the original gauge.
    r=(Q(2,5),Q(3,2))
    R0=1+sum(r)
    k=ext.count(3)
    e=tuple(u for u in ext if u!=3)
    s=[Q(i+2,2*i+7) for i in range(len(set(e)))]
    t=[R0*y for y in s]
    base=(*r,*t)
    masks=Counter(e)
    H=R.numerator(ext,rows,n)
    A,B,D,V=E.scaled(e,4,False)
    z=E.ZERO
    a,b,d=[q[z](*base,*([1]*(12-len(base)))) for q in (A,B,D)]
    raw=Q(0)
    for ((i,j,l),v),p in H.items():
        raw+=p(dim)*prod(x**z0 for x,z0 in zip(base,v) if z0)/(a**(i+2*dim)*b**(j+2*dim)*d**(l+dim))
    raw*=prod(x**(1+dim) for x in r)*prod(x**masks[j] for j,x in zip(sorted(masks),t))
    raw*=R0**(4-2*k+2*dim)/R.rising_ratio(k)(dim)
    ref=direct(ext,rows,n,dim,r,s)
    assert raw==ref,(n,dim,raw,ref)
    return str(ref)


def run():
    out={"beta":[],"gauge":[]}
    for i,e,rows in E.data([3,23,26]):
        for n in [0,1,2]:
            # Include a real 01-source power whenever available.
            item=next((row for row in rows if int(row[2][0])==n),rows[0])
            ref=compare(e,[item],n,2)
            out["beta"].append(dict(i=i,source=item,n=n,exact=ref))
        if i==23:
            a=R.evaluate(i,e,rows,0,3)
            b=R.evaluate(i,e,rows,0,3,shifted=True)
        else:
            c,n=(3,1) if i==3 else (0,0)
            a=R.evaluate(i,e,rows,n,c)
            b=R.evaluate(i,e,rows,n,c,gauge=3,full=True)
        E.checkeq(a,b)
        out["gauge"].append(dict(primary=a,independent=b))
        print(i,a["b"],flush=True)
    assert any(row["exact"]!="0" for row in out["beta"])
    (R.results/"v20rthree_check.json").write_text(json.dumps(out,indent=1)+"\n",encoding="utf8")


if __name__=="__main__":
    run()
