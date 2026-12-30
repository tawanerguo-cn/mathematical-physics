"""Abelian secondary-current real SS bare K3q;4 (CF^2 F), exact CDR.

Two angular tensor structures are projected before the Dalitz integral.
The Gauss function left by the Dalitz integral is zero-balanced. Its
epsilon differential system and all endpoint counterterms are explicit.
"""
from collections import defaultdict
from functools import lru_cache
from math import comb
from itertools import product
from pathlib import Path
import json
import sympy as s
from endpoints import _read
from v20end_barnes import H,e,evaluate,truncate
from moments_ggg_weight import integrate
from moments_gpl import shuffle
ROOT=Path(__file__).resolve().parents[1]
M=2*H+1
p=1-3*e
h=1-2*e
Q=s.Rational
x,y,t,u,n=s.symbols('x y t u n')

def trunc(v,lo=-3,hi=2):
    a=s.expand(v)
    return s.expand(sum(e**i*a.coeff(e,i) for i in range(lo,hi+1)))

@lru_cache(None)
def primary():
    # Coupling, Dirichlet and angular Jacobian. The Born decay current
    # M/(M-1) (I-nn^T) is not included in this primary density.
    Y=1-t
    P2=1/u-(1+t)**2/Y**2+2*t*(1-u)/(H*Y**2*u)
    P0=(1-u)*((1+t)**2/Y**2+1-2*e)/u
    m=[]
    for P in [P0,-(M-1)*P2/M]:
        terms=[]
        for (a,b),c in s.Poly(s.cancel(P*u*Y**2),t,u).terms():
            A,B,C,D=H+a,2-6*e,e+b,H
            terms.append((4*c,[A,B,C,D],[2*H,A+B,C+D]))
        m.append(evaluate(terms,3))
    # Independent Born normalization, through the last available term.
    b=[]
    for i,f in [(0,1),(1,4*M/(M-1))]:
        b.append(evaluate([(f,[H+p+i,H+p+i,2*H],[2*H+2*p+2*i,H,H])],4))
    ss=trunc(sum(i*j for i,j in zip(m,b)),-1,3)
    ref=json.loads((ROOT/'results/v20end_barnes.json').read_text(encoding='utf-8'))
    assert s.expand(ss-_read(ref['3']['SS_before_bubble']))==0
    return tuple(m)

def polar():
    # T = (a b c) tr decay/M after summing which parton is the gluon.
    a,b,c=1-x,1-y,x+y-1
    T=H*(a*(b*b+c*c)+b*(c*c+a*a)+c*(a*a+b*b))+2*(a*a+b*b+c*c)-6*e*a*b*c
    D=lambda z:1+(2/H-1)*z
    J=y*y*D(a)+x*x*D(b)
    L=x*y*(D(c)-D(a)-D(b))
    return T,J,L

@lru_cache(None)
def phi_ends(k):
    # Phi(v=0), Phi(v=1) incl. spin prefactor. v=1-w.
    r,a,b,d=[(H,p,p,1),(H+1,p,p,1),(H+2,p-2,p,p*(p-1)/(2*(M+2))),
             (H+2,p-1,p-1,p*p/(2*(M+2)))][k]
    return (evaluate([(d,[r+a,r+b,2*r],[r,r,2*r+a+b])],4),
            evaluate([(d,[r+a+b,2*r],[r,2*r+a+b])],4))

def unpack(poly,high):
    out=defaultdict(int)
    z=s.expand(s.cancel(poly*H))
    assert not s.denom(z).has(e)
    for (i,j),val in s.Poly(z,x,y).terms():
        out[max(i,j),min(i,j)]+=s.expand(val*sum(e**r for r in range(high+1)))
    return {ij:trunc(a,0,high) for ij,a in out.items()}

@lru_cache(None)
def edges(k):
    # At w=0 use the ordinary Beta value. At w=1 the zero-balanced
    # Gauss function has constant and log coefficients only at leading power.
    a=b=c=0
    for (i,j),v in unpack(polar()[0],4).items():
        a+=v*evaluate([(1,[h+i,h+j],[2*h+i+j])],3)
        const=-s.harmonic(i)-s.harmonic(j)+sum(
            (2*e)**r*(2*s.zeta(r+1)-s.harmonic(i,r+1)-s.harmonic(j,r+1)) for r in range(1,4))
        b+=v*const
        c-=v
    z,d=phi_ends(k)
    A=trunc(d*a,0,3)
    B=trunc(z*b,0,3)
    C=trunc(z*c,0,4)
    return trunc((A/2-B)/e-C/e**2)

# Sparse products: (epsilon power, w power, (1-w) power, GPL word on w)
def add(*items):
    z=defaultdict(int)
    for a in items:
        for k,v in a.items():z[k]+=v
    return {k:s.expand(v) for k,v in z.items() if v}

def shift(a,r=0,i=0,j=0,c=1,prefix=()):
    return {(l+r,m+i,n+j,prefix+w):c*v for (l,m,n,w),v in a.items() if l+r<=2}

def mul(a,b):
    z=defaultdict(int)
    for (l,i,j,w),c in a.items():
        for (m,q,r,u),d in b.items():
            if l+m<=2:
                for v,x in shuffle(w,u).items():z[l+m,i+q,j+r,v]+=c*d*x
    return {k:s.expand(v) for k,v in z.items() if v}

def sc(a,rat):
    return add(*(shift(a,r,c=v) for r,v in truncate(rat,2).items()))

@lru_cache(None)
def I(i,j):
    """Dalitz x integral I_ij(w). h=1-2e, f=w I_00, g=(1-w)(f'-4ef/w)."""
    if i<j:return I(j,i)
    if i==0 or (i,j)==(1,0):
        f={(0,0,0,(1,)):-1}
        b=evaluate([(1-4*e,[h,h],[2*h])],2)
        g=add({(r,0,0,()):b.coeff(e,r) for r in range(3)},shift(f,2,c=4,prefix=(0,)))
        for _ in range(2):f=add(shift(g,c=-1,prefix=(1,)),shift(f,1,c=4,prefix=(0,)))
        if i==0:return shift(f,i=-1)
        return sc(add(sc(shift(f,i=-1),h),sc(shift(f,i=-2,j=1),1-4*e),
                      shift(g,i=-1,c=-1)),1/h)
    if j:
        return shift(add(I(i,j-1),I(i-1,j),shift(I(i-1,j-1),c=-1)),i=-1)
    return sc(add(shift(I(i-1,0),c=i-1),sc(I(i-1,1),h)),1/(h+i-1))

@lru_cache(None)
def phi(k):
    """Angular response through e^2, including the complete high-spin tail."""
    a,b=phi_ends(k)
    z=add({(m,1,0,()):a.coeff(e,m) for m in range(3)},
          {(m,0,1,()):b.coeff(e,m) for m in range(3)})
    # sum_{n>=2} R(n) (v^n-v). Only the e^2 coefficient contributes.
    R=[Q(3,2)/(n**2*(n-1)**2),Q(9,5)/((n+1)*n**2*(n-1)**2),
       Q(27,10)/((n-1)*n*(n+1)*(n+2)),Q(9,5)/(n**2*(n+1)*(n+2))][k]
    d=defaultdict(int)
    check=0
    for term in s.Add.make_args(s.apart(R,n)):
        top,bot=s.fraction(term)
        row=s.Poly(bot,n)
        m=row.degree()
        j=int(row.nth(m-1)/m/row.LC())
        c=top/row.LC()
        assert m in (1,2) and s.cancel(term-c/(n+j)**m)==0
        # Li_1(v)=-G_0(w), Li_2(v)=zeta2-G_{1,0}(w).
        d[2,0,-j,(0,) if m==1 else (1,0)]-=c
        if m==2:d[2,0,-j,()]+=c*s.zeta(2)
        for i in range(1,2+j):d[2,0,i-j,()]-=c/i**m
        d[2,0,1,()]+=c*(s.harmonic(1+j,m)-(s.zeta(2) if m==2 else 0))
        if m==1:check+=c
    assert check==0
    return add(z,d)

@lru_cache(None)
def partial(i,j):
    # w^i (1-w)^j. Entries are pole center and signed order.
    if j==0:return {(0,-i):1}
    if i==0:return {(1,-j):(-1)**abs(j)}
    if j>0:return {(0,-i-k):(-1)**k*comb(j,k) for k in range(j+1)}
    if i>0:return {(1,-j-k):(-1)**abs(j)*comb(i,k) for k in range(i+1)}
    d=defaultdict(int)
    for t in (partial(i+1,j),partial(i,j+1)):
        for a,b in t.items():d[a]+=b
    return d

def finite_terms(k):
    p=polar()[max(0,k-1)]
    vals=add(*(sc(I(*ij),v) for ij,v in unpack(p,2).items()))
    logs={(j,0,0,u):2**u.count(0)*(-1)**u.count(1)
          for j in range(3) for u in product((0,1),repeat=j)}
    raw=mul(mul(vals,phi(k)),logs)
    arr=defaultdict(int)
    for (l,i,j,w),c in raw.items():
        if k<=1:i-=1;j-=1
        for (a,m),v in partial(i,j).items():arr[l,a,m,w]+=v*c
    z=s.expand(sum(c*e**l*integrate(a,m,w) for (l,a,m,w),c in arr.items() if c))
    assert z.free_symbols<={e}
    return z

def calculate():
    A,B=primary()
    out={'primary_trace':A,'primary_axis':B}
    val=[]
    ext=evaluate([(1,[],[H])],4)
    for k in range(4):
        edge=edges(k) if k<2 else 0
        reg=finite_terms(k)
        val.append(trunc(ext*(edge+reg)))
        out['edge'+str(k)]=edge
        out['finite'+str(k)]=reg
        if __name__=='__main__':print('structure',k,val[-1],flush=True)
    real=trunc(2*(A*val[0]+B*sum(val[1:])),-3,1)
    ref=json.loads((ROOT/'results/v20end_barnes.json').read_text(encoding='utf-8'))['FFf']
    total=s.expand(_read(ref['known_cut'])+real)
    out.update(SS_real=real,SS_real_virtual=s.expand(_read(ref['SS_virtual'])+real),
               secondary_RR=s.expand(_read(ref['PS_real'])+real),
               secondary_RV=s.expand(_read(ref['PS_virtual'])+_read(ref['SS_virtual'])),
               secondary_complete=total)
    if __name__=='__main__':print('SS_real',real,'secondary',total,sep='\n',flush=True)
    assert total.coeff(e,-3)==0
    assert s.expand(total-out['secondary_RR']-out['secondary_RV'])==0
    return out

if __name__=='__main__':
    d=calculate()
    (ROOT/'results/v20endface_ss.json').write_text(json.dumps(d,default=str,indent=2)+'\n',encoding='utf-8')
