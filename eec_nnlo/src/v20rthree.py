"""RR v3-positive ray. b=-epsilon, return [x^(n-k)] of Q(x,b) at fixed b.

The v3 beta integral is included. External x^eta, (1+x)^(-J) and G_3 are
not part of this function. Only one detector direction is marked; all detector
pair counts have already been folded into the rows of v20_RR.jsonl.gz.
"""
from collections import Counter,defaultdict
from functools import lru_cache
from math import factorial,prod,comb
import json
import sympy as sy

import v20rhard_eval as E
import v20rhard_knot as K
from v20input import results, colors
from flint import ctx, fmpq as Q, fmpq_poly as Poly, fmpq_series as Rat


@lru_cache(None)
def plans():
    return json.loads((results/"v20rthree_scan.json").read_text(encoding="utf-8"))["rows"]


def rising_ratio(k):
    """Gamma(eta-k)/Gamma(eta) as inverse polynomial."""
    return prod((Poly([3-j,2]) for j in range(1,k+1)),start=Poly([1]))


def numerator(ext,rows,n,gauge=4):
    """Unintegrated source monomials, omitting R^(-2*k) and rising_ratio(k)^(-1).

    Derivatives hitting V^n are expanded by a finite source convolution.
    The remaining detector powers and D-derivatives are independent factors.
    """
    assert n>=0
    k=ext.count(3)
    assert k in (1,2)
    e=tuple(t for t in ext if t!=3)
    norm=prod(factorial(j-1) for j in Counter(e).values())
    r=E.ring()
    zero,one=r.constant(0),r.constant(1)
    A,B,D,V=E.scaled(e,gauge,n>0)
    T=defaultdict(Poly)
    for c,j,m,p,q in rows:
        m=tuple(map(int,m))
        assert sum(m)==len(ext)-2
        if m[0]<=n:
            T[m]+=Poly([0]*j+[Q(p,q)])
    if not T:
        return {}
    pref=E.falling(k-3,-2,n)/factorial(n)/norm
    @lru_cache(None)
    def coeff(m,num,kind):
        if not num:
            return one if not any(m) else zero
        F=V if kind=="V" else D
        if num==1:
            return F.get(m,zero) if any(m) else zero
        ans=zero
        for a in E.parts(m):
            if a in F and any(a):
                ans+=F[a]*coeff(E.sub(m,a),num-1,kind)
        return ans
    @lru_cache(None)
    def power0(j):
        if not j:
            return one
        return V.get(E.ZERO,zero)**j
    @lru_cache(None)
    def vcoeff(d):
        return sum((comb(n,l)*power0(n-l)*coeff(d,l,"V")
                    for l in range(min(n,sum(d))+1)),zero)
    @lru_cache(None)
    def attach(m):
        a,b=sum(m[1:4]),sum(m[4:7])
        d=m[7:]
        detector=prod((F[tuple(int(i==j) for j in range(10))]**m[i]
                       for F,I in ((A,(1,2,3)),(B,(4,5,6))) for i in I if m[i]),start=one)
        degree=3+n-k
        weight=(E.falling(-degree,-2,a)*E.falling(-degree,-2,b)
                /prod(factorial(j) for j in m[1:7]))
        return [(degree+a,degree+b,1+n+l,
                 detector*coeff((0,)*7+d,l,"D"),
                 weight*E.falling(-1-n,-1,l)/factorial(l))
                for l in range((sum(d)+1)//2,sum(d)+1)]
    out=defaultdict(Poly)
    for m,p in T.items():
        src=p*pref*(-1)**sum(m)*prod(factorial(i) for i in m)
        for d in (E.parts(m) if n else [E.ZERO]):
            if d[0]!=m[0]:
                continue
            v=vcoeff(d)
            if not v:
                continue
            for a,b,l,u,c in attach(E.sub(m,d)):
                base=src*c
                for h,w in (v*u).terms():
                    out[(a,b,l),tuple(map(int,h[:len(set(e))+2]))]+=base*w
    return {key:value for key,value in out.items() if value}


def shifted_expression(O,T,k):
    """Both Ordinary and Folded use R^4. Restore the v3 integral's R^(-2k)."""
    table,s=O.expression(T)
    unit=(O.units if isinstance(O,K.Folded) else O.unit)[0]
    factor,v=E.power(unit,-2*k)
    den=Rat(rising_ratio(k).coeffs())
    return {E.plus(t,v): Poly((Rat(p.coeffs())*factor/den).coeffs())
            for t,p in table.items()},s


def evaluate(i,ext,rows,n,col,top=0,show=False,gauge=None,full=False,paths=None,shifted=False,
             template=None):
    """One input group, color and generalized power. Returns exact Laurent rows."""
    ctx.cap=max(ctx.cap,18,top+14)
    plan=plans()[str(i)]
    assert tuple(ext)==tuple(plan["masks"])
    k=plan["k"]
    reduced=tuple(plan["reduced"])
    subset=[r for r in rows if r[0]==col]
    assert subset
    fold=plan["kind"]=="fold"
    gauge=4 if gauge is None else gauge
    if template is None:
        T=numerator(ext,subset,n,gauge)
    else:
        assert template.ext==tuple(ext) and template.gauge==gauge and template.col==col
        T=template.specialize(n)
    summary=dict(i=i,masks=ext,n=n,x_power=n-k,k=k,c=col,color=colors[col],
                 records=len(subset),source_monomials=len(T),gauge=gauge,
                 method=plan["kind"],full=full,shifted=shifted,branches=[],b={})
    if template is not None:
        summary["source_monomials"]=sum(map(len,T.values()))
        summary["R_powers"]=sorted(T)
    if not T:
        return summary
    total=defaultdict(int)
    for branch in plan["paths"]:
        if fold:
            assert not full
            O=K.Folded(reduced,tuple(branch["knots"]),gauge,shifted=shifted)
        else:
            O=E.Ordinary(reduced,gauge,full)
        if paths:
            order=tuple(paths[tuple(branch.get("knots",()))])
        elif gauge==4 and not full and not shifted:
            order=tuple(branch["order"])
        else:
            c=O.F if fold else O.C
            opt,stats=E.fullorder(c["polys"],O.active,True,18,8)
            if not opt or opt[0]:
                raise NotImplementedError((i,gauge,stats,opt))
            order=tuple(opt[3])
        assert sorted(order)==list(O.active)
        H,s=(shifted_expression(O,T,k) if template is None else template.expression(O,T))
        rays=E.audit(O.D,H,O.active,False) if H else []
        bad=[q for q in rays if not q[1] and q[2]<=0]
        if bad:
            raise ArithmeticError((i,"zero slope",bad))
        N=len(order)+s+top
        if N<0:
            continue
        if show:
            print("case",i,n,col,len(T),len(H),s,order,flush=True)
        values=E.action(O.D,E.vectors(H,N),order,E.mzv(min(N,8)),N,show)
        if fold and O.fused:
            coeff=K.correction(N)
            values=[sum(values[j]*coeff[h-j] for j in range(h+1)) for h in range(N+1)]
        for j,x in enumerate(values):
            total[j-len(order)-s]+=x
        summary["branches"].append(dict(knots=branch.get("knots",()),order=order,keys=len(H),
                                         gamma_poles=s,rays=len(rays),bad=bad))
    summary["b"]={str(j):str(sy.expand(t)) for j,t in sorted(total.items()) if sy.expand(t)}
    return summary


if __name__=="__main__":
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument("group",type=int)
    p.add_argument("color",type=int)
    p.add_argument("n",type=int)
    p.add_argument("--top",type=int,default=0)
    p.add_argument("--show",action="store_true")
    a=p.parse_args()
    i,e,rows=next(E.data([a.group]))
    print(json.dumps(evaluate(i,e,rows,a.n,a.color,a.top,a.show),indent=2))
