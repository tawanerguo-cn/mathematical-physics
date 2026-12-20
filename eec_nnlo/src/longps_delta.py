"""Difference of longitudinal and transverse PS. Check both contact terms before angular projection."""
from contextlib import redirect_stdout
from io import StringIO
import json
import sympy as s
from longps_classical import ROOT,z,symbols,reduce,limits
from longps_moment import term,eps

def open_difference():
    rows=json.loads((ROOT/'results/longps_hpl.json').read_text())
    transverse=json.loads((ROOT/'results/ps_hpl.json').read_text())
    assert rows[0]==transverse[0]
    with redirect_stdout(StringIO()):
        a=reduce(rows[0])[0]
        L=reduce(rows[1])[0]
        T=reduce(transverse[1])[0]+5*a/3
    f=s.Poly(s.cancel(L-T),*symbols)
    assert -1 not in limits(f.as_expr()) and -1 not in limits(f.as_expr(),True)
    return f

def open_integral(poly,k):
    ans=0
    for m,t in poly.terms():
        coeff=s.Poly(s.cancel(t*z**5),z)
        for (n,),v in coeff.terms():
            ans+=v*term(n+k-4,m)
    f=ans.expand()
    assert all(f.coeff(eps,j)==0 for j in (-3,-2,-1))
    return f.coeff(eps,0)

def small_contact():
    # Leading power for isotropic F through O(nu). Compare transverse G of moments_v0.
    def D(n,k):
        a=s.Rational(1,n+1)
        b=-2*s.harmonic(n)-3*a
        c=-4*s.zeta(2)+8*s.harmonic(n,2)+9*a*a
        return a*(1 if k==0 else b if k==1 else c+b*b)
    def m(n):return (1-(n+2)*(s.zeta(2)-s.harmonic(n+1,2)))/2
    F=[D(1,0)+D(3,0),
       D(1,1)+D(3,1)-D(1,0)+2*D(2,0)-D(3,0),
       (D(1,2)+D(3,2))/2-D(1,1)+2*D(2,1)-D(3,1)
       +s.Rational(3,4)-3*m(1)+4*m(2)-s.Rational(5,2)*m(3)]
    nu=s.Symbol('nu')
    G=s.sympify(json.loads((ROOT/'results/moments_v0.json').read_text())['ps'],locals={'nu':nu})
    P=s.expand(3*sum((f-G.expand().coeff(nu,i-1))*nu**(i-1) for i,f in enumerate(F)))
    assert P.coeff(nu,-1)==P.coeff(nu,0)==0
    return F,P.coeff(nu,1)

def back_contact():
    x,r,d=s.symbols('x r d')
    a=1-x
    b=2-x
    h=2*r-1
    w=(1-d)/d
    om=a/(a+w)
    D=b*b*om-x*x-2*a*(1-om)
    # Integrals of log R against azimuthal harmonics with r weighting.
    primitive=s.integrate(r*(h*h-s.Rational(1,3)),r)
    I0=s.integrate(s.cancel(primitive/(r*(1-r))),(r,0,d))
    I1=s.integrate(w*r*r*h,(r,0,d))+s.integrate(r*(1-r)*h,(r,d,1))
    I2=s.integrate(w**2*r**3,(r,0,d))+s.integrate(r*(1-r)**2,(r,d,1))
    raw=-s.Rational(9,2)*(D*I0-8*b*om*I1-4*om*I2)*om.diff(d)/om
    val=3*d/2+s.Rational(3,4)*(1+x/(x*d-1)+(1-x)/(x*d-1)**2)
    assert s.cancel(raw-val)==0
    return s.apart(val,d),s.integrate(s.Rational(3,4)*(3+s.log(1-x)),(x,0,1))

def generate():
    F,d0=small_contact()
    back,d1=back_contact()
    f=open_difference()
    vals=[open_integral(f,k) for k in range(6)]
    assert vals[0]+d0+d1==vals[1]+d1==0
    c=s.expand(6*(vals[1]-vals[2]))
    print('open',vals)
    print('C',c,c.evalf(35))
    print('contacts',d0,d1)
    report=dict(definition='Delta_PS = L_PS - 3/2 B_f,PS - 5/3 A_Pg at mu=Q, Born normalization, color stripped.',
       symbols=list(map(str,symbols)),encoding='ordinary powers of (l,y,Z,T,U,V,B) as in longps_classical, then coefficient',
       terms=[[list(m),str(s.factor(t))] for m,t in f.terms()],
       small=limits(f.as_expr()),back=limits(f.as_expr(),True),open_z_powers=list(map(str,vals)),
       C=str(c),C_decimal=str(c.evalf(45)),isotropic_small_nu_powers_minus1_to1=list(map(str,F)),
       back_integrand=str(back),delta0=str(d0),delta1=str(d1))
    (ROOT/'results/longps_delta.json').write_text(json.dumps(report,indent=2)+'\n')
    return report

if __name__=='__main__':generate()
