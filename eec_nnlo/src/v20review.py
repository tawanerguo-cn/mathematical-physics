"""An independent global cut check on the secondary-secondary Fff residue.

No fan, per-cone Mellin inversion, endpoint insertions or quadrature.
The normalization below always refers to a=alpha_s/(2*pi), b=-epsilon.
"""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import product
from math import prod
import json
from flint import fmpq as Q, fmpq_poly as Poly, fmpq_series, ctx
import sympy as sp
from v20kernel import results, family
from v20input import getlines

def falling(a,d):
    return prod((a-i for i in range(d)),start=Poly([1]))

def global_rows(i,swap=False):
    """Leading coefficient at x=0 in a section with x as radial variable.

    y = x p, v=V/x, u=U/x, lambda=L, t_i=T_i/sqrt(x). For the second
    direction exchange the spectators first and transfer every source.
    """
    f=family('RV',i)
    assert f.M==(0,3) and f.e in ((3,3,3,7,7),(3,3,3,7,11))
    assert not swap or i==17
    @lru_cache(None)
    def lead(n,mask):
        # Substitute z=1 at the level of the K polynomial *only*. Its
        # coefficient at the minimal degree in sqrt(x) is extracted below.
        p=f.s[n][mask]
        parts=defaultdict(Q)
        for a,c in p.terms():
            q,ch,u,v,*rest=a[:-1]
            l,m,n=rest if len(rest)==3 else [0,*rest]
            if swap:
                assert not (m+n)%2
                q,v,l=-q+u+v+l+(m+n)//2,l,v
            parts[(q,ch,u,v,l,m,n)]+=c
        parts={k:c for k,c in parts.items() if c}
        degree=lambda j:2*(j[0]+j[1]-j[2]-j[3])-j[5]-j[6]
        low=min(map(degree,parts))
        return low,[(k,c) for k,c in parts.items() if degree(k)==low]
    # Check the polynomial assumed in the Dirichlet integral from source data.
    _,K=lead(3,f.zero)
    p,X,U,V,L,m,n=sp.symbols("p X U V L m n")
    k0=sum(sp.Rational(str(c))*p**q*U**u*V**v*L**l*m**a*n**b
           for (q,x,u,v,l,a,b),c in K)
    assert not sp.expand(k0-((1+p*V+(L if i==17 else 0))**2+(1+p*V)*V+U+m*n))
    data=defaultdict(Poly)
    counts=Counter()
    for color,j,h,g,w,t,beta,keys in f.expanded(5):
        assert color==5
        counts['input']+=1
        a=s=0
        P=Poly([0]*j+[w*(-1)**g])*falling(Poly([2,1]),h)
        q,ch,u,v,*rest=t
        l,m,n=rest if len(rest)==3 else [0,*rest]
        if swap:
            assert not (m+n-beta[-1])%2
            q,v,l=-q+u+v+l+(m+n-beta[-1])//2+1,l,v
        # After extracting x^{-(2+4b)} from the Mellin weight, the
        # monomial has no residual b dependence in the x direction.
        a=2*(q+ch-u-v-2)-m-n+beta[-1]
        pieces=[]
        for key in keys:
            value,terms=lead(*key)
            a+=value
            pieces.append(terms)
        assert a>=0
        if a:continue
        counts['leading']+=1
        for z in product(*pieces):
            w=prod(c for _,c in z)
            t=tuple(x+sum(d[k] for d,c in z) for k,x in enumerate((q,ch,u,v,l,m,n)))
            data[(*t[:1],*t[2:],beta[-1],g)]+=P*w
    return {k:v for k,v in data.items() if v},dict(counts)

def gamma_list(key):
    """Gamma arguments as (integer intercept, integer b-slope)."""
    q,u,v,l,m,n,H,g=key
    assert not (m+n-H)%2
    z=(m+n-H)//2
    v-=q
    a=3+g-u-v-z
    # G*Beta(2+4b,J) times (-1)^g (-eta)_fall,g / Gamma(eta+g).
    # The remaining factors 1/(1+b), cos(pi b) and e^(-3 gamma b)
    # are applied only after combining the rational integrals.
    num=[(2,4),(m-z,1),(n-z,1),(u,0),(v,-1),(z,-1),(a,4),
         (q,1),(v+2*a-l-q,6)]
    den=[(1,1),(5,8),(H,2),(v+2*a-l,7)]
    if l:
        num.extend([(l,0),(2*a-l,8)])
        den.append((2*a,8))
    return num,den

@lru_cache(None)
def gamma_shift(arg):
    """Gamma(j+sb)=(numerator/denominator)*Gamma(1+sb)."""
    j,s=arg
    a=prod((Poly([k,s]) for k in range(min(1,j),max(1,j))),start=Poly([1]))
    assert a
    return (a,Poly([1])) if j>0 else (Poly([1]),a)

def valuation(p):
    return next(i for i,c in enumerate(p.coeffs()) if c)

def rat(x,y,high):
    i,j=valuation(x),valuation(y)
    shift=i-j
    if shift>high:return {}
    cap=high-shift+1
    assert cap<=ctx.cap
    a=fmpq_series(x.coeffs()[i:],prec=cap)/fmpq_series(y.coeffs()[j:],prec=cap)
    return {k+shift:c for k,c in enumerate(a.coeffs()) if c}

def expand(rows,high=1):
    grouped=defaultdict(lambda:defaultdict(Q))
    for key,P in rows.items():
        num,den=gamma_list(key)
        x=P
        y=Poly([2,2])   # t1,t2 Jacobian and the Born spin factor
        cnt=Counter()
        for sign,L in ((1,num),(-1,den)):
            for j,s in L:
                cnt[s]+=sign
                a,b=gamma_shift((j,s))
                if sign<0:a,b=b,a
                x*=a
                y*=b
        assert sum(s*c for s,c in cnt.items())==-3
        idx=tuple(sorted((s,c) for s,c in cnt.items() if c and s))
        for deg,r in rat(x,y,high).items():
            grouped[idx][deg]+=r
    out=defaultdict(lambda:sp.S.Zero)
    for key,t in grouped.items():
        if not t:continue
        # Euler's constant cancels identically. cos(pi b) is inserted
        # through Gamma(1+b)Gamma(1-b)/[Gamma(1+2b)Gamma(1-2b)].
        key+=((1,1),(-1,1),(2,-1),(-2,-1))
        jac=[sp.S.One]
        for k in range(1,high-min(t)+1):
            jac.append(sp.expand(sum(sp.zeta(m)*sum(n*(-s)**m for s,n in key)*jac[k-m]
                                     for m in range(2,k+1))/sp.Integer(k)))
        for d,r in t.items():
            for j in range(high-d+1):
                out[d+j]+=sp.Rational(str(r))*jac[j]
    return {k:sp.expand(v) for k,v in sorted(out.items()) if sp.expand(v)}

def reference(high=1):
    """Use only the separate triple-collinear SS integral from the older cut."""
    b=sp.Symbol('b')
    old=json.loads((results/'v20end_barnes.json').read_text(encoding='utf8'))
    ss=sp.sympify(old['3']['SS_before_bubble'],locals={'e':-b})
    # 2H exp(-gamma b) Gamma(H)/[(3+2b)Gamma(2H)]
    rho=2*(1+b)/((3+2*b)*(1+2*b))
    lg=sum(sp.zeta(k)*((-1)**k-(-2)**k)*b**k/k for k in range(2,high+3))
    rho=sp.series(rho*sp.exp(lg),b,0,high+3).removeO()
    cot=sp.series(sp.pi*b*sp.cot(sp.pi*b),b,0,high+3).removeO()
    a=sp.expand(ss*4*rho*cot/(16*b))
    return {k:a.coeff(b,k) for k in range(-2,high+1)}

def audit():
    # Check that these are *all* the physical secondary-secondary routings.
    ss=[(i,r[1]) for i,(e,M,R) in enumerate(getlines('RV')) for r in R
        if r[-1]==5 and M==[0,3]]
    assert sorted(ss)==[(11,314),(11,316),(17,315)]
    total=defaultdict(lambda:sp.S.Zero)
    report={}
    for i,swap in [(11,False),(17,False),(17,True)]:
        rows,cnt=global_rows(i,swap)
        A=expand(rows)
        report[f"{i}_{int(swap)}"]={**cnt,'monomials':len(rows),'A':{k:str(w) for k,w in A.items()}}
        for k,v in A.items():total[k]+=v
    total={k:sp.expand(v) for k,v in total.items() if sp.expand(v)}
    expected=reference()
    assert total==expected,(total,expected)
    return dict(rows=report,regulator="b=-epsilon",A3_SS_Fff={k:str(v) for k,v in sorted(total.items())},
                K3_SS_e1=str(-16*total[1]),V0_SS_increment=str(total[1]/3),
                exact_jet_equal=True)

if __name__=='__main__':
    data=audit()
    print(json.dumps(data,indent=2))
    (results/'v20review.json').write_text(json.dumps(data,indent=2)+'\n',encoding='utf8')
