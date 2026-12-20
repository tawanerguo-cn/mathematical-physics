"""A closed Gamma product per source monomial, arbitrary n, for eight m=1 groups."""
from collections import Counter
from functools import lru_cache
from math import factorial,prod
import sympy as sy

from v20rthree_fast import Template, E, R
from v20rhard_knot import gamma_int

SUPPORTED=(3,20,29,79,101,117,148,154)
DOUBLE=(38,64)
SLOPE=(2,2,1)


def geometry(ext):
    e=tuple(t for t in ext if t!=3)
    pair,=set(t&28 for t in e if (t&28).bit_count()==2)
    assert all((t&28).bit_count() in (1,2) for t in e)
    gauge,=[i for i in (2,3,4) if not (pair>>i)&1]
    return e,pair,gauge


def shift(e,pair,gauge,scale,k,a,b,d,v):
    # Monomial integral: Gamma(j+s*b) for j,s in upper and inverse for lower.
    levels=Counter(e)
    masks=sorted(levels)
    for i,h in zip(masks,v[2:],strict=True):
        levels[i]+=h
    degree=[a,b,d]
    G=Counter()
    angular=Counter()
    for m,t in levels.items():
        G[(m&3)+(4 if (m&28)==pair else 0)]+=t
        angular[m&28]+=t
    legs=[i for i in (2,3,4) if i!=gauge]
    i,j=[1+v[u]-angular[1<<m] for u,m in enumerate(legs)]
    w=sum(degree)+2*k-4-scale-sum(levels.values())
    h=i+j-angular[pair]
    upper=[(i,1),(j,1),(h,2),(w-h,1)]
    lower=[(i+j,2),(w,3)]
    # Integrate the scale of the three Schwinger parameters, then the simplex.
    upper.append((sum(degree)-sum(levels.values()),5))
    lower.extend(zip(degree,SLOPE))
    p=[t-G[1<<idx] for idx,t in enumerate(degree)]
    upper.extend(zip(p,SLOPE))
    joint=[m for m in (3,5,6) if G[m]]
    if len(joint)>1:
        raise ValueError("two pair sums need 3F2")
    if joint:
        m=joint[0]
        head=sum(p[j] for j in range(3) if m>>j&1)
        step=sum(SLOPE[j] for j in range(3) if m>>j&1)
        upper.append((head-G[m],step))
        lower.extend([(head,step),(sum(p)-G[m],5)])
    else:
        lower.append((sum(p),5))
    residue=Counter(upper)
    residue.subtract(lower)
    return tuple(sorted((i,j,t) for (i,j),t in residue.items() if t)),prod(
              factorial(j-1) for j in levels.values())


def factor(basis,gamma):
    p=R.Rat([1])
    offset=0
    for i,j,t in basis:
        u,l=gamma(i,j)
        if t>0:
            p*=u**t
        else:
            p/=u**(-t)
        offset+=l*t
    return p,offset


def correction(n):
    out=[sy.S.One]
    for k in range(1,n+1):
        out.append(sum(((-1)**j*(3-3**j)*sy.zeta(j)*out[k-j]
                        for j in range(2,k+1)),sy.S.Zero)/k)
    return out


class Gamma:
    def __init__(self,i,ext,rows,col,top=0):
        if i not in SUPPORTED:
            raise ValueError(i)
        self.e,self.pair,self.gauge=geometry(ext)
        self.tpl=Template(ext,rows,col,self.gauge)
        assert len(self.tpl.v0)==1
        self.top=top
        self.i=i
        self.col=col
        self.gamma=lru_cache(None)(gamma_int)

    def solve(self,n):
        top=self.top
        R.ctx.cap=max(R.ctx.cap,top+16)
        terms=self.tpl.specialize(n)
        w={}
        for h,t in terms.items():
            for ((a,b,d),v),p in t.items():
                key,q=shift(self.e,self.pair,self.gauge,h,self.tpl.k,a,b,d,v)
                w[key]=w.get(key,R.Poly())+q*p
        # Each term has at most 4+1+3+1 Gamma functions upstairs.
        res=R.Rat([0])
        for key,coeff in w.items():
            if not coeff:
                continue
            p,off=factor(key,self.gamma)
            assert off<=9
            res+=p*R.Rat([0]*(9-off)+coeff.coeffs())
        res/=R.Rat(R.rising_ratio(self.tpl.k).coeffs())
        assert res.prec>9+top
        sc=correction(9+top)
        b={}
        for i in range(10+top):
            v=sy.expand(sum(sy.Rational(str(res[j]))*sc[i-j] for j in range(i+1)))
            if v:
                b[str(i-9)]=str(v)
        return dict(i=self.i,col=self.col,n=n,x_power=n-self.tpl.k,gauge=self.gauge,
                    monomials=sum(map(len,terms.values())),gamma_products=len(w),b=b)
