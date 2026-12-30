"""Abelian secondary-current insertions in CF^2 TF nf, a=alpha_s/(2 pi).
Only the double-primary measurement is inclusive in the secondary system.
"""
from __future__ import annotations
import json
from pathlib import Path
import mpmath as mp
import sympy as s
from ibp_pp import coefficients
from ibp_moments import moment
from ibp_check import GRID, direct

OUT=Path(__file__).resolve().parents[1]/'results'

def pp(z,L=0):
    """C_abvp,PP, color stripped, MS-bar. L=log(mu^2/Q^2)."""
    A,Q1,*_=coefficients(z)
    return (4*mp.zeta(3)-mp.mpf(55)/12-mp.mpf(L))*A-Q1

def ratios(e):
    """Dimensionally exact timelike rho, rV, rR, stripped of coupling and color."""
    e=mp.mpf(e)
    if not -mp.mpf('.45')<e<0:
        raise ValueError('use -0.45 < eps < 0')
    g=mp.gamma
    norm=mp.exp(mp.euler*e)
    rho=2*(1-e)/(3-2*e)*norm*g(1-e)/g(2-2*e)
    rv=-(2-e+2*e**2)/((1-2*e)*e**2)*norm*g(1+e)*g(1-e)**2/g(1-2*e)*mp.cos(mp.pi*e)
    rr=(4/e**2-12/e+10-4*e)*norm*g(1-e)**2/g(3-3*e)
    return rho,rv,rr

def projected_trace():
    d,u,h=s.symbols('d l2 s')
    # Terms proportional to D1 or D2 lead to scaleless integrals. Set them to zero.
    x=-(h+u)**2/4
    y=-u**2/4
    w=-h**2/4
    num=2*(16*x+4*(d-4)*(x-y+w))+(d-4)*(16*y+4*(d-4)*(y-x+w))
    trace=s.factor(num/(2*(d-2)*h))
    assert s.cancel(trace+2*h-(d-8)*u+2*u**2/h)==0
    e=s.symbols('eps')
    co=s.Poly(trace.subs(d,4-2*e),u)
    # D0^2/(D0 D1 D2) -> -s I2/2
    tri=co.nth(0)
    bub=s.factor(co.nth(1)-h/2*co.nth(2))
    proj=s.factor(tri/(h*e**2)+bub/(e*(1-2*e)))
    assert s.cancel(proj+(2-e+2*e**2)/(e**2*(1-2*e)))==0
    return dict(projected=trace,triangle=tri,bubble=bub,rational_form_factor=proj)

def symbolic():
    e=s.symbols('eps')
    # Exponentiate logs of the Gamma factors through e^4 with the Euler constant removed.
    def gseries(w):
        a,b,c=[s.Rational(w(i),i)*s.zeta(i) for i in range(2,5)]
        return 1+a*e**2+b*e**3+(c+a*a/2)*e**4
    def tr(expr,n):
        return expr.series(e,0,n+1).removeO().expand()
    rho=tr(2*(1-e)/((3-2*e)*(1-2*e)),4)*gseries(lambda i:1-2**i)
    v=tr(-(2-e+2*e**2)/(1-2*e),4)*gseries(lambda i:(-1)**i+2-2**i)*tr(s.cos(s.pi*e),4)
    r=tr((4-12*e+10*e**2-4*e**3)/((1-3*e)*(2-3*e)),4)*gseries(lambda i:2-3**i)
    def trunc(expr,n=4):
        a=expr.expand()
        return sum(e**i*a.coeff(e,i) for i in range(n+1))
    rho,v,r=map(trunc,(rho,v,r))
    vref=-2-3*e+e**2*(-8+7*s.pi**2/6)+e**3*(-16+7*s.pi**2/4+14*s.zeta(3)/3)
    vref+=e**4*(-32+14*s.pi**2/3+7*s.zeta(3)-73*s.pi**4/720)
    rref=2+3*e+e**2*(s.Rational(19,2)-7*s.pi**2/6)+e**3*(s.Rational(109,4)-7*s.pi**2/4-50*s.zeta(3)/3)
    rref+=e**4*(s.Rational(639,8)-133*s.pi**2/24-25*s.zeta(3)-71*s.pi**4/720)
    assert s.expand(v-vref)==s.expand(r-rref)==0
    spec=trunc(rho*(v+r))/e**2
    delta=s.factor(-s.expand(spec).coeff(e,1)/2)
    assert s.expand(spec).coeff(e,0)==1
    # BCK arXiv:0906.2987, eq. (15), SU(3): divide by Nc CF = 4.
    corr=(s.Rational(55,3)-16*s.zeta(3))/4
    assert s.simplify(delta+corr)==0
    A,A1,Q1,X2,X3,L=s.symbols('A A1 Q1 X2 X3 L')
    X=A+e*(A1+2*Q1)+e**2*X2+e**3*X3
    prod=tr(s.exp(3*L*e),3)
    cuts={'VV_tree_CT':(A+e*(A1+L*A))/(2*e),
          'RV':-trunc(rho*v*X*prod,3)/(2*e**3),
          'RR':-trunc(rho*r*X*prod,3)/(2*e**3)}
    cuts['sum']=sum(cuts.values())
    laur={k:{str(i):s.factor(s.expand(x).coeff(e,i)) for i in range(-4,1)} for k,x in cuts.items()}
    assert not any(laur['sum'][str(i)] for i in range(-4,0))
    assert s.expand(laur['sum']['0']+Q1-(delta-L)*A)==0
    return dict(projected_trace=projected_trace(),rho=rho,rV=s.expand(v/e**2),rR=s.expand(r/e**2),
                spectral=s.expand(spec),correlator_constant=corr,delta=delta,plus=s.Integer(1),
                PP_Laurent=laur,PP_from_B=s.factor((delta+s.Rational(5,3)-L)*A+3*s.Symbol('B')/2))

def closed(delta):
    tab=json.loads((OUT/'ibp_pp.json').read_text())
    A=dict(tab['Q0'])
    Q1=dict(tab['Q1'])
    terms={k:s.factor(delta*s.sympify(A.get(k,0))-s.sympify(Q1.get(k,0))) for k in sorted(set(A)|set(Q1))}
    z,t=s.symbols('z tau',positive=True)
    def expr(z):
        return sum(s.sympify(str(k),locals={'z':z,'lt':s.log(1-z),'zeta2':s.zeta(2),'L2z':s.polylog(2,z)})*
                   s.sympify(str(v),locals={'z':z}) for k,v in terms.items())
    small=s.factor(expr(z).series(z,0,1).removeO())
    end=expr(z).subs(z,1-t).subs(s.polylog(2,1-t),s.zeta(2)-s.log(t)*s.log(1-t)-s.polylog(2,t))
    back=s.expand((t*end).series(t,0,1).removeO()).xreplace({s.log(t):s.Symbol("lt")}).subs(t,0)
    return dict(coefficients=terms,small_z=small,back_to_back_times_tau=back)

def main():
    mp.mp.dps=38
    sym=symbolic()
    exact=closed(sym['delta'])
    moments={k:s.expand(sym['delta']*moment('Q0',k)-moment('Q1',k)) for k in (0,1,2)}
    vals={}
    for z in GRID:
        c=pp(z)
        a,b,*_=direct(z)
        ref=(4*mp.zeta(3)-mp.mpf(55)/12)*a-b
        dev=abs(ref-c)
        aa,_,_,bb,_=coefficients(z)
        alt=mp.mpf(3)/2*bb+(4*mp.zeta(3)-mp.mpf(35)/12)*aa
        assert max(dev,abs(c-alt))<mp.mpf('1e-31')
        vals[z]=dict(closed=c,mass_subtraction=ref,absolute_deviation=dev)
        print(z,mp.nstr(c,17),mp.nstr(dev,4),flush=True)
    result=dict(convention='a^3 CF^2 TF nf, sigma0(d), PP only, MSbar at mu=Q',dps=mp.mp.dps,
                symbolic=sym,closed=exact,moments_6z1plusk_times_1minusz=moments,points=vals)
    print('delta',sym['delta'],'moments',moments,'endpoint',exact['small_z'],exact['back_to_back_times_tau'])
    (OUT/'abvp.json').write_text(json.dumps(result,default=str,indent=2)+'\n')

if __name__=='__main__':
    main()
