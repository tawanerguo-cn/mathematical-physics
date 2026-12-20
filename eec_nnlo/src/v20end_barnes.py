"""Direct three-body small-angle jet at CF F and CF F^2, independent of the SIA moments.

Catani-Grazzini eq. (57) with the secondary-pair bubble. Two measured
primary-secondary pairs via a shifted Barnes second lemma; one secondary pair
via finite beta sums. h=alpha_s/(4*pi) in the output, e=epsilon.
"""
from pathlib import Path
from functools import lru_cache
from math import comb,factorial
import sympy as s
from endpoints import _read,CF,F
import json
ROOT=Path(__file__).resolve().parents[1]
e,r,Y,X,V,m=s.symbols('e r Y X V m')
H=1-e

def sums(f):
    """Sum rational function f over m>=1 by partial fractions; simple poles cancel."""
    out=0
    simple=0
    for t in s.Add.make_args(s.apart(f,m)):
        p,q=s.fraction(t)
        pol=s.Poly(q,m)
        n=pol.degree()
        assert n>0 and not p.has(m)
        a=pol.nth(n-1)/n/pol.LC()
        assert a.is_Integer and a>=0 and s.expand(q-pol.LC()*(m+a)**n)==0
        c=p/pol.LC()
        if n==1:simple+=c
        out+=c*((s.zeta(n) if n>1 else 0)-s.harmonic(a,n))
    assert s.expand(simple)==0
    return s.expand(out)

@lru_cache(None)
def tail_sum(p,q,j):
    """sum_m (m+j)^(-p) sum_{l>=m} l^(-q), needed at weight four only."""
    assert q in (2,3) and p+q==4
    z=s.zeta(4)*(s.Rational(7,4) if q==2 else s.Rational(5,4))
    for i in range(1,j+1):
        z-=(s.zeta(q)-s.harmonic(i-1,q))/i**p
        z+=sums(1/(m**q*(m+i)**p))
        z-=sum(s.Rational(1,k**q*(k+i)**p) for k in range(1,j-i+1))
    return z

@lru_cache(None)
def sigma0(n):
    # Residues at integer m and m-e. The two gamma ratios have equal
    # expansion to order two. Their common O(e^2) multiplies O(e).
    g=(3*n+1)
    num=(m-1+e)*(m-(n+1)*e)*(m+1-(n+1)*e)
    # The O(e^2) correction to the product of Gamma ratios is
    # D*(zeta2-H_{m-1}^2), where H^2 denotes the harmonic sum of weight two.
    D=s.Rational(n*n+(n-1)**2+(n+1)**2-1-g*g,2)
    conv=0
    a0=a1=a2=0
    for j in range(4):
        # Partial fraction of R in m: four moving simple poles g*e-j.
        residue=s.expand((-1)**j*num.subs(m,g*e-j)/(factorial(j)*factorial(3-j)))
        v,w,u=[residue.coeff(e,k) for k in range(3)]
        z2,z3,z4=[s.zeta(k)-s.harmonic(j,k) for k in (2,3,4)]
        conv-=v*(tail_sum(2,2,j)+2*tail_sum(1,3,j))
        a0+=v*z2
        a1+=w*z2+v*(2*g+1)*z3
        a2+=u*z2+w*(2*g+1)*z3+v*(3*g*g+3*g+1)*z4
    a2+=-D*conv+s.zeta(2)*a0
    return s.expand(a0+e*a1+e**2*a2)

def gprod(num,den):
    """Separate rational terms and regularized Gamma(1+b e) multiplicities."""
    mult={}
    fac=s.S.One
    for sign,arr in [(1,num),(-1,den)]:
        for arg in arr:
            x=s.expand(arg)
            a,b=int(x.subs(e,0)),int(x.coeff(e))
            assert x==a+b*e,(x,a,b)
            mult[b]=mult.get(b,0)+sign
            if a>=1:
                fac*=s.rf(1+b*e,a-1)**sign
            else:
                fac*=s.rf(a+b*e,1-a)**(-sign)
    return fac,tuple(sorted((b,p) for b,p in mult.items() if b and p))

@lru_cache(None)
def germ(key,hi):
    a=[s.S.One]
    for k in range(1,hi+1):
        a.append(s.expand(sum(a[k-j]*s.zeta(j)*sum((-b)**j*p for b,p in key)
                              for j in range(2,k+1))/s.Integer(k)))
    return a

def truncate(x,hi):
    """Taylor expansion of a rational function with possible pole at e=0."""
    p,q=s.fraction(s.cancel(x))
    P,Q=s.Poly(p,e),s.Poly(q,e)
    if p==0:return {}
    n=min(i for i, in Q.monoms())
    low=min(i for i, in P.monoms())-n
    vals={}
    for i in range(low,hi+1):
        vals[i]=s.expand((P.nth(i+n)-sum(Q.nth(n+j)*vals[i-j] for j in range(1,i-low+1)))/Q.nth(n))
    return vals

def evaluate(parts,hi):
    groups={}
    for coeff,num,den in parts:
        f,key=gprod(num,den)
        groups[key]=groups.get(key,0)+coeff*f
    result=0
    for key,rat in groups.items():
        vals=truncate(rat,hi)
        if not vals:continue
        a=germ(key,hi-min(vals))
        for i,val in vals.items():
            result+=sum(a[j]*val*e**(i+j) for j in range(hi-i+1))
    return s.expand(result)

def kernel():
    # X=s12/s, V=s13/s, Y=x1+x2, r=x1/Y. Twice the color-stripped kernel.
    p=-(2*r-2*V-X)**2/X**2+(4*(1-Y)/Y+Y*(2*r-1)**2+(1-2*e)*(Y-X))/X
    return [(i-2,j,u-1,l,v) for (i,j,u,l),v in s.Poly(s.cancel(p*X**2*Y),X,V,Y,r).terms()
            if i+j>0]  # i+j=0 is the scaleless term with 1/Gamma(0).

def ss(n,hi=2):
    parts=[]
    for i,j,p,l,v in kernel():
        u=i+2*e
        for a in range(j+1):
            fac=s.rf(-u,a)*s.rf(-j,a)/s.rf(H,a)/factorial(a)
            for b in range(j-a+1):
                k=a+b
                A,B=H+k,4-2*n*e+i+p
                C,D=2-(n+1)*e+l+j-k,2-(n+1)*e+k
                parts.append((4*v*fac*comb(j-a,b),[H+u,H+j,A,B,C,D],
                              [H,H,2+i+j,A+B,C+D]))
    return evaluate(parts,hi)

def params(n,i,j):
    return (-j-n*e,1+i-(n-1)*e,2-(n+1)*e,2+j-e,5+i-(3*n+1)*e)

def xi(n,i,j):
    a,b,c,d,g=params(n,i,j)
    return [a,b,c,a+d,b+d,c+d],[a+b+d,a+c+d,b+c+d]

def sigma(n,i,j):
    # List of (factor, i, j) for Xi_ij; None means the base first moment.
    a,b,c,d,g=params(n,i,j)
    if j:
        return [(-u,v,w) for u,v,w in sigma(n,i,j-1)]+[(d-1,i,j-1),(-a,i,j)]
    if i==-1:return [(1,None,None)]
    if i==0:return [(1,None,None),(b-1,-1,0),(-(g-1),0,0)]
    if i==-2:return [(1,None,None),(-b,-2,0),(g,-1,0)]
    raise ValueError(i)

def isotropic():
    # Same spin-averaged splitting kernel, but now averaged over the full
    # secondary orientation at fixed s12 and primary momentum fraction.
    t=1-Y
    d=3-2*e
    p=4*t/(Y*X)*(1-1/d)+(Y/X-1)*(1-2*e+1/d)
    return [(i-1,0,u-2,0,v) for (i,u),v in s.Poly(s.cancel(p*X*Y**2),X,Y).terms()]

def ps(n,hi=2,average=False):
    parts=[]
    unbalanced=[]
    for i,j,p,l,v in (isotropic() if average else kernel()):
        a,b,c,d,g=params(n,i,j)
        beta=3+i-2*n*e
        num=[H+j+n*e,beta+p]
        den=[H,2+i+j,a,d+l+H]
        # At most linear growth and one simple pole in the Barnes variable.
        R=s.cancel(s.rf(d-m,l)/s.rf(g+m,p))
        pole=s.cancel(R*(g+m)).subs(m,-g)
        slope=s.cancel(R-pole/(g+m)).expand().coeff(m)
        const=R.subs(m,0)-pole/g
        assert s.cancel(R-slope*m-const-pole/(g+m))==0
        terms=[(const+pole/(g-b),i,j),(-pole/(g-b),i+1,j)]
        if slope:
            terms.extend((slope*k,u,w) for k,u,w in sigma(n,i,j))
        for coeff,u,w in terms:
            if coeff==0:continue
            fac=8*v*coeff
            if u is None:
                unbalanced.append((fac,num,den))
            else:
                rnum,rden=xi(n,u,w)
                parts.append((fac,num+rnum,den+rden))
    known=evaluate(parts,hi)
    pref=evaluate(unbalanced,hi)
    assert s.expand(pref/e).subs(e,0).is_finite and pref.subs(e,0)==0
    return s.expand(known+sum(pref.coeff(e,i)*sigma0(n).coeff(e,j)*e**(i+j)
                             for i in range(1,hi+1) for j in range(hi-i+1)))

def secondary(ps3,ss3):
    """Bare Abelian secondary current in CF^2 F. PS combined, SS virtual only."""
    m=3-2*e
    rv=(-(2-e+2*e**2)*(1-s.pi**2*e**2/2+s.pi**4*e**4/24)/(e**2*(1-2*e)),
         [1+e,H,H],[1-2*e])
    rr=(4/e**2-12/e+10-4*e,[H,H],[3-3*e])
    rate=evaluate([rv,rr],2)
    vertex=evaluate([rv],2)
    longitudinal=evaluate([(2*m,[H,H+1,H,2*H],[H,2*H+1,3*H]),
                            (2*m/H,[H,H,2*H-1,H+1],[H,2*H,3*H])],1)
    assert rate.coeff(e,0)==s.Rational(3,2) and longitudinal.coeff(e,0)==s.Rational(9,2)
    iso=ps(3,2,True)
    diff=s.expand(iso-ps3)
    assert diff.coeff(e,-1)==diff.coeff(e,0)==0
    # Independent longitudinal-minus-transverse result in derivations/longps_delta.md
    assert s.expand(-2*longitudinal*diff).coeff(e,1)/48==s.Rational(39,64)
    def tr(x):return s.expand(sum(e**k*s.expand(x).coeff(e,k) for k in range(-3,2)))
    psall=tr(2*(rate*ps3+longitudinal*diff))
    ssv=tr(2*vertex*ss3)
    return {'PS_isotropic':iso,'secondary_longitudinal':longitudinal,
            'PS_real_virtual':psall,'SS_virtual':ssv,'PS_virtual':tr(2*vertex*ps3),
            'PS_real':tr(psall-2*vertex*ps3),'known_cut':tr(psall+ssv)}

def bubble():
    # -4 rho*pi*e*cot(pi e)/e. Single bubble, both sides of the cut.
    return evaluate([(-8*(1-e)*(1-s.pi**2*e**2/3)/(e*(3-2*e)),[1-e],[2-2*e])],2)

def derive():
    out={}
    for n in (2,3):
        a,b=ps(n,n),ss(n,n)
        total=s.expand(a+b)
        if n==3:
            full=s.expand(total*bubble())
            total=sum(e**k*full.coeff(e,k) for k in range(-2,2))
        out[n]={'PS_before_bubble':a,'SS_before_bubble':b,'K':s.expand(total),'master':sigma0(n)}
        print('K'+str(n),out[n]['K'],flush=True)
    out['FFf']=secondary(out[3]['PS_before_bubble'],out[3]['SS_before_bubble'])
    return out

def verify(out):
    d=json.loads((ROOT/'results/v20end_match.json').read_text(encoding='utf-8'))
    for n in (2,3):
        key='K2_total_required' if n==2 else 'K3_total_required'
        t=out[n]['K']
        for k,v in d[key]['q'].items():
            delta=s.expand(t.coeff(e,int(k))-_read(v).coeff(CF).coeff(F,n-1))
            assert delta==0,(n,k,delta)
    value=s.expand(out[3]['K'].coeff(e,1)+4*out[2]['K'].coeff(e,2))
    assert s.expand(value-_read(d['Uff_inferred']['q']['0']))==0,value
    jet=s.expand(_read(d['J3_known_local']['q']['0']).coeff(CF).coeff(F,2)-value/3)
    return {'Uff_direct':str(value),'Jq3_ff_direct':str(jet),
            'input':'Catani-Grazzini hep-ph/9908523 eq.(57), single bare timelike bubble, secondary Abelian vertex and one-point real correction',
            'checks':'K2, K3 through orders fixed by pole structure and lower matching. Uff agrees with angular result. FFf PS polarization difference reproduces +39/64.',
            'FFf_status':'PS real+virtual and SS virtual only, bare cut. Missing SS real and primary or interference contributions.'}

if __name__=='__main__':
    x=derive()
    y=verify(x)
    print(y)
    (ROOT/'results/v20end_barnes.json').write_text(json.dumps({**x,**y},default=str,indent=2)+'\n',encoding='utf-8')
