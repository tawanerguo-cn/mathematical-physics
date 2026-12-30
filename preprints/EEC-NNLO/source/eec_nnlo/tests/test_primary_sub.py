"""Run from eec_nnlo/ with OPENBLAS_NUM_THREADS=1 python tests/test_primary_sub.py."""
from pathlib import Path
import sys, json
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
import numpy as np
import sympy as sp
from scipy.special import roots_jacobi,gamma
from mpmath import mp
import abrr_checks as trace
from abrr_wick import pairings, matrix
import primary_sub as sub
import primary_sub_mp as mult


def check_trace():
    A,B,u,S,D,n,m=sp.symbols('A B u S D n m')
    T=sp.Matrix([[0,S/2,(A-u)/2,n],[S/2,0,(B-u)/2,m],
                 [(A-u)/2,(B-u)/2,u,0],[n,m,0,-1]])
    def wick(mode):
        # Slash coefficients p1,p2,K,n = 0,1,2,3. 4 is the photon, 5 the massive link.
        out=0
        defs=[((5,0,4),1,A),((5,2,4),1,A),((4,1,5),-1,B),((4,2,5),-1,B)]
        for a,sg,X in defs:
            for b,sh,Y in defs:
                word=(0,)+a+(1,)+b[::-1]
                val=0
                for sign,pairs in pairings(tuple(range(8))):
                    edges=[(word[i],word[j]) for i,j in pairs]
                    c=4*sign*(-1)**mode
                    for k in range(4,6-mode):
                        paths=[q for q in edges if k in q]
                        for q in paths:edges.remove(q)
                        if len(paths)==1:c*=D
                        else:edges.append(tuple(sum(q)-k for q in paths))
                    for i,j in edges:c*=T[i if i!=5 else 3,j if j!=5 else 3]
                    val+=c
                out+=sg*sh*sp.factor(val)/(X*Y)
        return out
    G,c,d,f,g=sub.born_coefficients(A,B,u,S,D,A+B+S-u)
    assert sp.cancel(wick(0)-G)==0
    assert sp.cancel(wick(1)-c-d*n**2-f*n*m-g*m**2)==0
    eps=sp.symbols('eps')
    J=G.subs({D:4-2*eps,u:0,S:1-A-B})
    assert sp.cancel(J/(8*(1-eps))-sub.antenna(A,B,eps))==0
    # No 1/S^2, 1/x^2 or 1/y^2 after cancelling the common numerator.
    den,mon,M=matrix(4)
    for i,p in enumerate(den):
        for j,k in zip(*np.nonzero(M[i])):
            a=mon[k]
            if p.count(2)==2: assert 1 in a
            if p.count(5)==2: assert 2 in a
            if p.count(2)+p.count(5)==2: assert any(t<=2 for t in a)
    return 'two Born tensor identities, massless antenna, all Wick denominator bounds passed'


def check_integral():
    e=sp.Symbol('eps')
    pi=sp.pi
    zeta=sp.zeta
    c=2*(1-e)*(2-3*e)/e**2-2*(1-e)**2/e-2*e
    assert sp.cancel(c-(4-12*e+10*e**2-4*e**3)/e**2)==0
    # exp(gamma e)*Gamma(1-e)^2/Gamma(1-3e)
    h=sum((2-3**k)*zeta(k)*e**k/k for k in range(2,5))
    I=sp.series(c/((2-3*e)*(1-3*e))*(1+h+h**2/2),e,0,3).removeO().expand()
    target=2/e**2+3/e+sp.Rational(19,2)-7*pi**2/6
    target+=e*(sp.Rational(109,4)-7*pi**2/4-50*zeta(3)/3)
    target+=e**2*(sp.Rational(639,8)-133*pi**2/24-25*zeta(3)-71*pi**4/720)
    assert sp.expand(I-target)==0
    V=-2/e**2-3/e-8+7*pi**2/6
    L,B0,B1,B2=sp.symbols('L B0 B1 B2')
    expr=(I+V)*(1+L*e+L**2*e**2/2)*(B0+e*B1+e**2*B2)
    assert sp.expand(expr).coeff(e,0)==sp.Rational(3,2)*B0
    assert not any(sp.expand(expr).coeff(e,j) for j in (-2,-1))
    def jac(a,b,n=6):
        t,w=roots_jacobi(n,a,b)
        return (t+1)/2,w/2**(1+a+b)
    numeric={}
    for ep in [-.11,-.5,-1.]:
        S=.354
        rho,w=jac(-ep,-2*ep-1)
        beta,q=jac(-ep-1,-ep-1)
        x=rho[:,None]*beta
        y=rho[:,None]*(1-beta)
        val=w@(x*y*sub.antenna(x,y,ep))@q
        val*=S**(-ep)*np.exp(ep*np.euler_gamma)/gamma(1-ep)
        numeric[str(ep)]=float(abs(val/sub.integrated(ep,S)-1))
    assert max(numeric.values())<3.e-13
    return {'I_at_mu2_S':str(I),'matched_through_finite':'3*B0/2','simplex_vs_gamma_rel':numeric}


def check_events():
    rng=np.random.default_rng(302711)
    v=rng.uniform(.08,.92,(12,7))
    u=.087
    out={}
    for z in [None,.537]:
        p5,p4,_,jr=sub.kin(v,u,z)
        r,b=v.T[4:6]
        err={'recoil':np.max(abs(p4-sub.recoil(p5))),
             'on_shell':np.max(abs(sub.dot(p5,p5))),
             'conservation':np.max(abs(np.sum(p5,axis=1)-[1,0,0,0])),
             'B_spinor':np.max(abs(sub.born(p4)/[trace.born(p) for p in p4]-1)),
             'P_spinor':np.max(abs(sub.p2(p5,jr/r,r*b,r*(1-b),u)/[trace.sums(p)['P'] for p in p5]-1))}
        if z is not None:
            err['SS_angle']=np.max(abs(u/(4*p5[:,2,0]*p5[:,3,0])-z))
        assert max(err.values())<2.e-12
        out[str(z)]=err
    for q in (0.,-1.,1.):
        try:sub.kin(v,q)
        except ValueError:continue
        raise AssertionError('u=0 endpoint or unphysical u accepted')
    return out


def check_limits():
    u=.089
    out={}
    for mode in ('soft','qg','qbarg','soft_qg','soft_qbarg'):
        h=10.**np.arange(-2,-9,-1)
        v=np.tile([.363,.592,.367,.234,.521,.416,.681], (len(h),1))
        if 'soft' in mode:v[:,4]=h
        if 'qg' in mode:v[:,5]=h
        if 'qbarg' in mode:v[:,5]=1-h
        p5,p4,_,jr=sub.kin(v,u)
        r,b=v.T[4:6]
        x,y=r*b,r*(1-b)
        S=jr/r
        row={'h':h.tolist()}
        for D in (4,6):
            t=sub.p2(p5,S,x,y,u,D)/sub.born(p4,D)*S/(2*sub.antenna(x,y,(4-D)/2))-1
            power=float('soft' in mode)+.5*float('g' in mode)
            slope=np.log10(abs(t[-3]/t[-2]))
            assert abs(slope-power)<.012,(mode,slope)
            row['D'+str(D)+'_relative']=t.tolist()
        a=sub.local(v,u)[0].T[1]
        t=sub.local(v,u,paired=True)[0].T[1]
        assert np.max(abs(a*np.sqrt(b*(1-b))))<10
        assert np.max(abs(t[:4]))<25
        row['C_RR_minus_S']=a.tolist()
        row['C_phi_pair_float64']=t.tolist()
        out[mode]=row
    with mp.workdps(100):
        vals={}
        for k in (4,8,12,18):
            h=mp.mpf(10)**(-k)
            v=['.363','.592','.367','.234',h,h,'.681']
            vals[k]=mult.local_C(v,'.089',True)
        assert abs(vals[12]-vals[18])<mp.mpf('1e-10')
        assert abs(vals[4]-out['soft_qg']['C_phi_pair_float64'][2])<mp.mpf('1e-6')
        out['paired_C_soft_qg_dps100']={str(k):mp.nstr(x,35) for k,x in vals.items()}
    return out


def check_Bss():
    # Separate numerical integration in u,S,polar angle. The azimuthal
    # polynomial is integrated exactly with cos(phi)=+/-1/sqrt(2).
    from scipy.special import roots_legendre
    from primary_sub_mc import orient
    from nlo_ss import components
    def integral(z,n):
        a,w=roots_legendre(n)
        a=(1+a)/2
        w/=2
        t,x,y=[v.ravel() for v in np.meshgrid(a,a,a)]
        h=t*(2-t)
        u=z/(1+np.sqrt(1-z))**2*h**3
        du=6*u*(1-t)/h
        v,f=orient(np.stack([x,y,t,t*0+.125],axis=1),u,z)
        c,j,_=sub.four(v,u,z)
        v[:,3]=.375
        d=sub.four(v,u,z)[0]
        return np.dot((w[:,None,None]*w[None,:,None]*w).ravel(),
                      (sub.born(c)+sub.born(d))*(du*j*f/32))
    out={}
    for k in (ROOT/'data/nine_z.txt').read_text().split():
        ref=float(components(k)[0])
        out[k]={'Bss':ref,'relative_20':float(integral(float(k),20)/ref-1),
                'relative_36':float(integral(float(k),36)/ref-1)}
        assert abs(out[k]['relative_36'])<2.e-9
    return out


def test_primary_sub():
    check_trace()
    check_integral()
    check_events()
    check_limits()
    check_Bss()


if __name__=='__main__':
    data={'Wick':check_trace(),'antenna':check_integral(),'events':check_events(),'limits':check_limits(),'NLO_SS':check_Bss()}
    print(data['Wick'],data['antenna'],data['events'],data['limits']['paired_C_soft_qg_dps100'])
    (ROOT/'results/primary_sub.json').write_text(json.dumps(data,indent=2)+'\n')
