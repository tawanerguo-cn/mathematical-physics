"""Rational parametrization and a sufficient GPL alphabet for exchange at fixed z.

This certificate addresses linear reducibility. It does not tabulate the large
coefficients of the final GPLs or evaluate them near coincident letters.
"""
from itertools import combinations
from pathlib import Path
import json
import sympy as S
OUT=Path(__file__).resolve().parents[1]/'results'
p,q,z,s,rho,h,t=S.symbols('p q z s rho h t')
r=p+q-1
a,b=1-p,1-q
c=1-r
k=a/b
Q=(1-p)/(1-z*p)
ss=(1-rho)/(1-r*rho)
hp=[0,1,1/r,-k*rho,-r*k*rho,-k,rho]
rp=[0,1,1/r,-k,-1/k,-1/(r*k),-k/r,-1/(r*r*k)]

def same(expr):
    assert S.cancel(S.together(expr))==0,expr

def geometry():
    x=s*p;y=s*Q
    same(r.subs(q,Q)-z*p*Q)
    same(S.det(S.Matrix([x,y]).jacobian([s,p]))+s*c.subs(q,Q)/(1-z*p))
    same(ss.diff(rho)+c/(1-r*rho)**2)
    g=s*s*r
    A=s*p-g;B=s*q-g;m=(1-s)*(1-r*s)
    Z=g*m/(A*B)
    same(1-g-A-B-m)
    same((A+B)**2-4*g*m-s**2*c**2)
    # D^2=d0^2+2*d1*t+d2*t^2 is the azimuthal discriminant.
    Y=B*(Z+(1-2*Z)*t)
    d0=S.cancel(g+B*Z)
    d1=S.cancel(d0*(A+B*(1-2*Z))-2*B**2*Z*(1-Z))
    d2=s*s*c**2
    same((g+A*t+Y)**2-4*B**2*t*(1-t)*Z*(1-Z)-(d0*d0+2*d1*t+d2*t*t))
    disc=4*s**4*r**2*a*b*m/(p-r*s)**2
    same(d2*d0**2-d1**2-disc)
    # Integrating by parts first removes all D^{-3} terms.
    rad=d0*d0+2*d1*t+d2*t*t
    same(d2*rad-(d2*t+d1)**2-disc)
    # Possible resultants when reducing the angular cubic denominator.
    same(rad.subs(t,-g/A)-(g*(B+m)/A)**2)
    same((s*c*d0+d1).subs(s,ss)-2*ss**2*r*b*c/(b+r*a*rho))
    same((s*c*d0-d1).subs(s,ss)-2*ss**2*r*a*c*rho/(b+r*a*rho))
    # Euler integration of dt/D, including the reflected (1-t) branch.
    T=r*(h-1)*(b*h+a*rho)/(c*(b+r*a*rho)*h)
    U=(1-r*h)*(b*h+r*a*rho)/(c*(b+r*a*rho)*h)
    D=ss*r*(b*h*h+a*rho)/((b+r*a*rho)*h)
    R=ss*r*(a+b*h)*(h-rho)/(c*(1-r*rho)*h)
    same(T+U-1)
    same(T.subs(h,1))
    same(T.subs(h,1/r)-1)
    same(T.diff(h)*ss*c*h-D)
    same(R-(g+A*T).subs(s,ss))
    # Algebraic identity using the two light-cone combinations, no square roots.
    same(ss*c*D+ss**2*c**2*T+(ss**2*r*c*(b-a*rho)/(b+r*a*rho))
         -h*2*ss**2*r*b*c/(b+r*a*rho))
    same(D.subs(h,1)-ss*r*(b+a*rho)/(b+r*a*rho))
    same(D.subs(h,1/r)-ss*(b+r**2*a*rho)/(b+r*a*rho))
    same(Z.subs(s,ss)-r*rho*c**2/((b+r*a*rho)*(a+r*b*rho)))
    same((1-Z).subs(s,ss)-a*b*(1-r*rho)**2/((b+r*a*rho)*(a+r*b*rho)))
    same(Z+g/A-g*(B+m)/(A*B))
    same((2*g+A+B)-s*(1+r))
    return dict(t=T,tbar=U,D=D,R=R,disc=disc)

def project(items,var):
    """Collect irreducible factors in the next variable over the rational field."""
    roots=set()
    pref=set()
    for obj in items:
        for f in S.fraction(S.cancel(obj)):
            for g,_ in S.factor_list(f)[1]:
                poly=S.Poly(g,var)
                assert poly.degree()<=1,(g,var)
                pref.add(poly.LC())
                if poly.degree()==1:roots.add(S.cancel(-poly.TC()/poly.LC()))
    return roots,pref

def matches(roots,alphabet):
    for f in roots:
        assert any(S.cancel(f-g)==0 for g in alphabet),f

def factors(items):
    result=set()
    for obj in items:
        for f in S.fraction(S.cancel(S.sympify(obj).subs(q,Q))):
            for g,_ in S.factor_list(f)[1]:
                if g.has(p):result.add(g)
    assert max(S.degree(g,p) for g in result)<=2
    return sorted(result,key=str)

def certificate():
    geo=geometry()
    # D itself has a quadratic numerator in h. It disappears via dt/D.
    roots,pref=project([geo['t'],geo['tbar'],geo['R'],h],h)
    matches(roots,hp)
    # All remaining dimensionless factors in rational, reflected and sign branches.
    blocks=[s,1-s,1-r*s,p-r*s,q-r*s,1-p*s,1-q*s,r,1+r,c,a,b,p,q]
    items=list(pref)+[S.sympify(g).subs(s,ss) for g in blocks]
    items.extend([rho,1-rho,1-r*rho,b+r*r*a*rho,1/(1-r*rho)])
    items.extend([geo['D'].subs(h,1),geo['D'].subs(h,1/r)])
    items.extend([j-i for i,j in combinations(hp,2)])
    roots2,pref2=project(items,rho)
    matches(roots2,rp)
    allp=list(pref2)+[i-j for i,j in combinations(rp,2)]+[1-z*p]
    pf=factors(allp)
    return dict(geometry=geo,letters_h=hp,letters_rho=rp,factors_p=pf,
                scope='Sufficient letters, not a minimal basis. Endpoint finite parts use a common polar cutoff.')

if __name__=='__main__':
    data=certificate()
    print(data['factors_p'])
    (OUT/'exch_alphabet.json').write_text(json.dumps(data,default=str,indent=2)+'\n')
