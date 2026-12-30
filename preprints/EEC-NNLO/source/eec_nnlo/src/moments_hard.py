"""Separate bare one-particle moment (CDR) and MS-bar hard coefficient N=3."""
from functools import lru_cache
from math import comb
import json,sympy as s
from moments_contact import D,nu
from moments_matching import ROOT,matching
from endpoints import total,CF,F
Q=s.Rational;Z=s.zeta(2);T=s.zeta(3)
A,B,u,e=s.symbols('A B u e')
@lru_cache(None)
def beta(a,b,c,d):
    """B(a+b*eps,c+d*eps) formal series. Arguments a,c integer nonnegative."""
    assert a>=0 and c>=0
    def f(i,j):
        z=j*e
        return 1/z if i==0 else s.prod(t+z for t in range(1,i))
    # Explicit rational factor. Expansion of logGamma(1+x).
    rational=s.cancel(f(a,b)*f(c,d)/f(a+c,b+d))
    pp=s.series(rational,e,0,4).removeO()
    return s.expand(pp*(1-b*d*Z*e**2+b*d*(b+d)*T*e**3))
def cut(expr,lo=-4,hi=3):
    t=expr.expand()
    return sum(t.coeff(e,j)*e**j for j in range(lo,hi+1))
N=1-Z*e**2/2-T*e**3/3
b=Q(2,3)
rho=cut(b*(1-e)*sum((2*e)**i for i in range(4))*sum((2*e/3)**i for i in range(4))*(1-3*Z*e**2/2-7*T*e**3/3))
k=cut(rho*(1-2*Z*e**2))
def born(weight):
    S=1-A-B
    f=(1-e)*(A**2+B**2)+2*S-2*e*A*B
    raw=0
    for (m,n),c in s.Poly(f*weight,A,B).terms():
        raw+=c*beta(m,-1,n,-1)*beta(m+n,-2,1,-1)
    return cut(raw*N,-1,2)

@lru_cache(None)
def three(m,n,p,l):
    assert m<=n and n>=0
    return cut(sum(comb(n,j)*beta(m+p+1,-(l+1),j+2,-2)*beta(p+n-j,-l,j+2,-2)*beta(j+1,-1,1,-1)
                   for j in range(n+1)),-2,1)

def four():
    ab=A*B
    S=1-A-B+u
    M=ab-u
    D2=(A+B)**2-4*u
    dim=3-2*e
    # multiply F and Hqq by (AB)^2.
    f=(1-e)*M*(A**2+B**2)+2*ab*((1+u)*S-e*M)
    h=(A-B)**2*S/2+S*M*ab*sum(e**j for j in range(4))
    norm=s.series(1/((dim-1)*(dim+2)),e,0,4).removeO()
    avg=((dim+1)*f*D2-8*u*h)*norm
    obs=Q(1,2)-((1-A)**2+(1-B)**2+(A+B)**2/2)/4
    coeff=s.Poly(f*obs-avg/8,A,B,u)
    merged={}
    for (i,j,p),c in coeff.terms():
        key=(min(i,j)-2,max(i,j)-2,p)
        merged[key]=merged.get(key,0)+cut(c,0,3)
    reg=0
    X=[0,0]
    for (m,n,p),c in merged.items():
        if n<0:
            assert (m,n)==(-1,-1) and p>0
            # In b*D(-eps)-k*D(-2eps) only the common and first log(u) terms survive.
            reg+=c.subs(e,0)*s.series(D(m,n,p),nu,0,2).removeO()
            continue
        for l in (1,2):X[l-1]+=cut(three(m,n,p,l)*c,-2,1)
    return [cut(f*N+reg.subs(nu,-l*e),-2,1) for l,f in enumerate(X,1)]

def derive():
    S0=Q(1,2)-((1-A)**2+(1-B)**2+(A+B)**2)/4
    gluon=2*born((A+B)**2/4)
    tree=born(S0)
    x1,x2=four()
    E=[2*tree,4*(b/e*tree+rho*x1),8*(b**2/e**2*tree+2*rho/e*(b*x1-k*x2))]
    E=[cut(q,hi=0) for q in E]
    print('H1g bare',gluon)
    print('deficits',E)
    bare=[cut(total(i+1).coeff(CF).coeff(F,i)*2**i-q,hi=0) for i,q in enumerate(E)]
    print('bare',bare)
    # Leading-nf H_g,2 vanishes at all eps orders.
    Hg=gluon.expand()+Q(7,12)/e
    assert Hg.expand().coeff(e,-1)==0
    result=[bare[0].coeff(e,0),bare[1].coeff(e,0)-Q(2,5)*Hg.coeff(e,1),
            bare[2].coeff(e,0)-Q(8,15)*Hg.coeff(e,2)+Q(8,25)*Hg.coeff(e,1)]
    result=list(map(s.expand,result))
    print('H',result)
    jet=2*(matching()['Hq3_plus_Hg3_plus_half_Jq3']-result[2])
    print('Jq3',jet,jet.evalf(24))
    return result,s.expand(jet),bare,Hg

def verify(result,jet,bare,Hg):
    from endpoints import _read
    dmz={k:_read(v) for k,v in json.loads((ROOT/'data/endpoints_dmz.json').read_text()).items()}
    # Take CA=0; only CF F^(n-1) and F^n monomials retained below.
    from endpoints import CA
    # At order three only the quark column appears, never use absent entries.
    gamma=[s.Matrix([[dmz['gT'+a+b+str(j)] for b in ('qg' if j<2 else 'q')] for a in 'qg']).subs(CA,0) for j in range(3)]
    bb=[dmz['b_0'].subs(CA,0),dmz['b_1'].subs(CA,0)]
    zz=[s.eye(2)]
    for n in range(1,4):
        t=gamma[n-1]
        for j in range(1,n):
            col=gamma[n-1-j]-j*bb[n-1-j]*s.eye(2)
            t+=zz[j]*col[:,:t.cols]
        zz.append(t.applyfunc(lambda x:s.expand(x/(n*e))))
    errors=[]
    for n in range(1,4):
        predicted=zz[n][:,0]/2
        if n>1:predicted+=zz[n-1][:,1]*Hg*CF
        total=s.expand(sum(predicted)).coeff(CF,1).coeff(F,n-1)
        err=cut(total+result[n-1]-bare[n-1],hi=0)
        errors.append(err)
        print('factorization residual',n,err)
        if n>1:
            pred_g=s.expand(predicted[1]).coeff(CF,1).coeff(F,n-1)
            assert s.expand(pred_g-(Q(4,3)/e)**(n-1)*(Hg-Q(7,12)/e))==0
    assert all(x==0 for x in errors)
    for n in [1,2]:
        assert s.expand(result[n-1]-(dmz[f'heeg{n}']+dmz[f'heeq{n}']).expand().coeff(CF).coeff(F,n-1))==0
    obj=dict(H_sum=result,Hq3_ff=result[2],Hg3_ff=s.Integer(0),Jq3_ff=jet,pole_and_finite_residual=errors,bare_sum=bare,Hg1=Hg)
    (ROOT/'results/moments_hard.json').write_text(json.dumps(obj,indent=2,default=str))
if __name__=='__main__':verify(*derive())
