"""Abelian primary-line matching at mu=Q. The final real integral is separate."""
from ibp_poles import e
from ibp_raw import generator,F,f,p,zeta3,OUT,remainders
from ibp_vv import antenna_h0
from lo import stripped
import sympy as s
import mpmath as mp
import nlo,json

def proof():
    add,q,l,x,y,w,T,h=generator(True)
    R=s.Rational
    b=R(2,3)
    qf=q.expand().coeff(F)
    ez=lambda t:sum((-t*e)**i/s.factorial(i) for i in range(4))
    I=(2/e**2+3/e+R(19,2)-7*p/6+e*(R(109,4)-7*p/4-50*zeta3/3))*ez(w)
    IB=(-1/(3*e**3)-R(14,9)/e**2+(-R(407,54)+11*p/18)/e-R(11753,324)+77*p/27+134*zeta3/9)*ez(2*w)
    VV=s.expand(q*q/2+l).coeff(F,1).coeff(f,1)
    res=s.expand(VV-1/(2*e)+IB+b/e*(I-qf))
    poles=[res.coeff(e,i) for i in range(-4,0)]
    assert poles==[0]*4 and s.expand(q).coeff(f)==b/e
    finite=s.expand(add+sum(s.expand(res-VV).coeff(e,-i)*T[i] for i in range(4))-b*h[1])
    H=s.Symbol('H')
    compact=s.expand(finite.subs(h[0],H+(-8+7*p/6+3*w-w**2)*T[0]))
    assert s.expand(compact-T[0]*(w*p/6+146*w/27+8*(x+y)/3-7*p/18+37*zeta3/9-R(5867,324))+H*(x+y)/3)==0
    return dict(VV=str(VV),qF=str(qf),IB=str(IB),I=str(I),residual=[str(q) for q in poles],
      finite_in_addition_to_Catani=str(compact.collect(T[0])))

def massive(m):
    if m>=1:return mp.mpf(0)
    if m<=0:raise ValueError('positive mass required')
    l=mp.log(m)
    return (5*(1-m*m)+(3*m*m+4*m+3)*l+
       (1+m)**2*(l*l-4*l*mp.log1p(m)-4*mp.polylog(2,-m)-mp.pi**2/3))

def project(z,step=15):
    # return A, integral A log S, A log^2 S, H0 and finite change to Catani
    z=mp.mpf(z)
    vals=mp.matrix(5,1)
    for i in range(-4*step,4*step+1):
        t=mp.mpf(i)/step
        r=mp.exp(-mp.pi*mp.sinh(t))
        t0=1/(1+r);v=r/(1+r)
        dt=mp.pi*mp.cosh(t)*v*t0/step
        D=v+(1-z)*t0
        x=(1-z)*t0/D; y=z*t0*v/D
        J=dt*t0*t0*v*v/(2*D**3)
        for a,S,m in ((x,y,1),(y,x,2)):
            T=a/v+v/a+2*S/(a*v)
            w=mp.log(S);L=mp.log(a*v)
            h=antenna_h0(a,v,S)[0]-(-8+7*mp.pi**2/6+3*w-w*w)*T
            d=T*(w*mp.pi**2/6+146*w/27+8*L/3-7*mp.pi**2/18+37*mp.zeta(3)/9-mp.mpf(5867)/324)-h*L/3
            vals+=J*m*mp.matrix([T,T*w,T*w*w,h,d])
    return list(vals)

def match(z,step=18,cat=None):
    if cat is None:cat=remainders(z,86)[3]
    z=mp.mpf(z)
    A,S1,S2,H,D=project(z,step)
    F0=2*(nlo.components(z)[0]+2*nlo.identical(z)-H-3*A/2)
    coeff=[S2-3*S1+(5-mp.pi**2/3)*A+F0,3*A-2*S1,A]
    return dict(A=A,logS=S1,logS2=S2,H0=H,F0=F0,soft_mass_poly=coeff,catani=cat,
        D3=cat+D,local_match=cat+D-10*F0/9)

def run():
    mp.mp.dps=48
    out=dict(proof=proof(),meaning='a^3 CF^2 TF nf stripped, Q=mu; local_match = D3 - 10 F0/9. Remaining integral not included.',
             polynomial='(u/b) times the primary RR-A density (PP+PS), small-u constant, log, log^2',points={})
    data=json.loads((OUT/'ibp_raw.json').read_text())['points']
    for z in sorted(data,key=float):
        cat=mp.mpf(data[z]['catani_finite'][3])
        d=match(z,22,cat)
        t=match(z,16,cat)
        d['step_effect']=max(abs(d[k]-t[k]) for k in ('D3','F0','H0'))
        d['Born_error']=abs(d['A']-stripped(mp.mpf(z)))
        assert d['step_effect']<mp.mpf('1e-10') and d['Born_error']<mp.mpf('1e-17')
        print(z,mp.nstr(d['F0'],12),mp.nstr(d['local_match'],12),mp.nstr(d['step_effect'],4),flush=True)
        out['points'][z]=d
        (OUT/'primary_match.json').write_text(json.dumps(out,default=str,indent=2)+'\n')
if __name__=='__main__':run()
