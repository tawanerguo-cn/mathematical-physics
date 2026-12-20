"""Exact Mellin moments for the EEC through order a^2. See derivations/moments.md.
General color, Born normalization, a=alpha_s/(2*pi), mu=Q. Import with PYTHONPATH=src.
"""
from functools import lru_cache
from pathlib import Path
from math import factorial, comb
import json
from sympy import Integer as I, Rational as Q, symbols, expand, zeta, harmonic, Matrix, Poly, factor, pi
import endpoints as ep

CF,CA,F,S=ep.CF,ep.CA,ep.F,ep.S
Z,T,U=map(zeta,[2,3,4])
BASE=Path(__file__).resolve().parents[1]
COE=json.loads((BASE/'data/nlo_coeffs.json').read_text())['coeffs']
Apoly={'g00':[[18,-39,18,0],2,10,2], 'g11':[[-4,18,-24,9],1,10,2]}
# M_g(0) = FP integral g(z)/z, Y_g = FP integral g(z)/(1-z).
M0=dict(g00=I(0),g11=-Z,g12=I(0),g21=4*T,g22=-3*T,g24=I(0),
        g31=7*U,g32=Q(21,2)*U,g34=-3*U,g35=5*Z**2)
Y=dict(g00=I(0),g11=I(0),g12=-Z,g21=-4*T,g22=3*T,g24=I(0),
       g31=7*U,g32=18*U,g33=33*U,g34=Q(35,4)*U)
def signed(n):
    """(1-z^n)/(1-z) = sign(n)*sum(z^j for j in signed(n))."""
    return range(min(n,0),max(n,0))

def unit(n):
    return 1 if n>0 else -1 if n<0 else 0

def trigamma(n):
    """Integer-argument Laurent finite part of polygamma(1,n)."""
    return Z-harmonic(n-1,2) if n>=1 else Z+harmonic(-n,2)

def coeff(g,n):
    """Coefficient of z^n log^0(z) as z -> 0. Only needed for n>=0."""
    if n<0: return I(0)
    if n==0:
        return {'g00':I(1),'g21':2*Z,'g22':Z,'g24':Z,'g31':6*T,'g34':8*T}.get(g,I(0))
    if g=='g23':return 1/n**2
    if g=='g11':return -1/n
    if g=='g21':return 2*harmonic(n)/n
    if g=='g22':return -2/n**2
    if g=='g32':return 6*sum(harmonic(k)/k for k in range(1,n))/n
    if g=='g35':
        r=[k+Q(1,2) for k in range(n)]
        return (2*sum(1/k**2 for k in r)-4*Z)/n+2*sum(1/k for k in r)/n**2
    if g in ('g00','g12','g24'):return I(0)
    raise NotImplementedError((g,n))

# g' = sum c z^(a-1)/(1-z) h(z). Entries with z^(a-1) and no
# denominator are written as the difference of two of these terms.
derivatives={
'g11':[(-1,1,'g00')],
'g21':[(-2,0,'g11')],
'g22':[(1,0,'g11'),(-1,1,'g11'),(1,1,'g12')],
'g31':[(-2,0,'g22')],
'g32':[(3,1,'g21'),(-6,1,'g24')],
'g33':[(-6,0,'g21'),(3,1,'g21'),(12,0,'g24')],
'g34':[(-Q(1,2),0,'g21'),(-2,0,'g24'),(3,1,'g24')],
'g35':[(2,Q(1,2),'g23'),(-4,1,'g24')]
}

@lru_cache(None)
def moment_g(g,s):
    """Hadamard finite part of integral z^(s-1) g(z)."""
    s=Q(s)
    if s==0: return M0[g]
    if g=='g00':return 1/s
    if g=='g12':return -1/s**2
    if g=='g24':return Z/s
    bd=coeff(g,I(0))-coeff(g,-s)
    if g=='g23':
        assert (s+Q(1,2)).is_integer
        return (bd+3*Z-trigamma(s+Q(1,2)))/s
    assert s.is_integer
    deriv=sum(c*moment_g(h,j+a) for c,a,h in derivatives[g] for j in signed(s))
    return expand((bd+unit(s)*deriv)/s)

def project(tab,p):
    """FP integral z^p sum_g g P(z)/(D z^(i/2) (1-z)^(j/2))."""
    total=I(0)
    for g,(pol,den,i,j) in tab.items():
        for q,b in enumerate(reversed(pol)):
            if not b:continue
            s=p+1+q-Q(i,2)
            if j==0:
                val=moment_g(g,s)
            elif j==2 and s.is_integer:
                val=Y[g]-unit(s-1)*sum(moment_g(g,m+1) for m in signed(s-1))
            else:raise ValueError((g,s,j))
            total+=Q(b,den)*val
    return expand(total)

@lru_cache(None)
def open_fp(n,p):
    """FP of z^p times open-angle coefficient, with endpoint log powers discarded.
    This equals the moment of its standard [0,1] plus-completion without contacts."""
    if not isinstance(p,int) or p<0:raise ValueError("p must be a nonnegative integer")
    if n==0:return I(0)
    if n==1:return expand(CF*project(Apoly,p))
    if n==2:
        lc,nlc,nf=[2*project(COE[name]['exact'],p) for name in ('Blc','Bnlc','BNf')]
        return expand(CF**2*lc+CF*(CA-2*CF)*nlc+CF*F*nf)
    raise NotImplementedError("No full open C in the moments module")

def closed(n,p):
    if n>2:raise NotImplementedError("No full closed C in the moments module")
    return expand(open_fp(n,p)+ep.v1(n)+(ep.v0(n) if p==0 else 0))

def cparam(n):
    """Coefficient of the *first* C-parameter moment normalized to Born."""
    return expand(6*(open_fp(n,1)-open_fp(n,2)))

def contacts(n):
    """Derivation from the two exact sum rules; not another independent input."""
    fp0,fp1=open_fp(n,0),open_fp(n,1)
    return (expand(ep.total(n)/2+fp1-fp0),expand(ep.total(n)/2-fp1))

def regmoment(n,p):
    """Monomial moment of the regular part obtained by removing all leading powers."""
    full=open_fp(n,p)
    if p==0:return full
    plus0=sum(c*(-1)**k*factorial(k)/I(p)**(k+1) for k,c in enumerate(ep.small(n)))
    plus1=sum(c*(-1)**k*factorial(k)*sum((-1)**j*I(comb(p,j))/I(j)**(k+1)
               for j in range(1,p+1)) for k,c in enumerate(ep.back(n)))
    return expand(full-plus0-plus1)
