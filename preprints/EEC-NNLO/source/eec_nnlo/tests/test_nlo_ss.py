"""Three tiers: direct gamma traces, K-integrated quadrature, analytic functions."""
from pathlib import Path
import json
import sys
import numpy as np
from mpmath import mp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
import nlo_ss as ss
POINTS=("0.01","0.05","0.1","0.25","0.5","0.75","0.9","0.95","0.99")


def angular_trace(z,h,K,n):
    """Numerical spin trace in the primary-pair rest frame. Independent of the scalar G expansion."""
    I=np.eye(2)
    O=np.zeros((2,2))
    p=[np.array(m) for m in ([[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]])]
    gamma=np.array([np.block([[I,O],[O,-I]])]+[np.block([[O,m],[-m,O]]) for m in p])
    eta=np.array([1,-1,-1,-1])
    def g(v): return (eta*v) @ gamma.reshape((4,16))
    def dot(v): return g(v).reshape(v.shape[:-1]+(4,4))
    r=np.sqrt(1-z+z*h*h)
    u=z*(1-h*h)*K*K/4
    S=1-K+u
    den=2*np.sqrt(S)
    k=np.array([K-2*u,0,0,K*r])/den
    d=np.array([K*h/den,np.sqrt(u*(1-h*h/(r*r))),0,h*(K-2*u)/(den*r)])
    assert abs((eta*k)@d)<1e-13 and abs((eta*d)@d+u)<1e-13
    x,weights=np.polynomial.legendre.leggauss(n)
    x=np.repeat(x,4)
    f=np.tile(np.pi/2*np.arange(4),n)
    vec=np.array([np.sqrt(1-x*x)*np.cos(f),np.sqrt(1-x*x)*np.sin(f),x]).T
    p1=np.column_stack((np.ones_like(x),vec))*np.sqrt(S)/2
    p2=p1*eta
    B=(K-K*r*x)/2
    A=K-B
    # gluon (a), photon (m), spinor (i,j)
    def block(v):
        return gamma[None,:,None]@dot(v)[:,None,None]@gamma[None,None,:]
    T=block(p1+k)/B[:,None,None,None,None]-block(p2+k).swapaxes(1,2)/A[:,None,None,None,None]
    bar=gamma[0]@T.conj().swapaxes(-1,-2)@gamma[0]
    P=dot(p1)[:,None,None]@T@dot(p2)[:,None,None]
    F=np.einsum('namij,namji,a,m->n',P,bar,eta,eta).real/8
    H=-np.einsum('nmij,nmji,m->n',np.einsum('namij,a->nmij',P,eta*d),
                 np.einsum('namij,a->nmij',bar,eta*d),eta).real/8
    G=1.5*(F-H/u)
    return float(np.dot(weights,G.reshape(n,4).mean(axis=1))/2)


def trace_check():
    rows=[]
    for z,h,K in [(0.17,0.65,0.32),(0.37,0.1,0.85),(0.56,0.41,0.186),(0.75,0.8,1.05),(0.995,0.02,1.35)]:
        with mp.workdps(45):
            f,r,L=ss._polynomial(mp.mpf(h),mp.mpf(z))
            G=float(mp.fsum(x*mp.mpf(K)**(n-3) for n,x in enumerate(f,1)))
        num=angular_trace(z,h,K,96)
        rows.append(dict(z=z,h=h,K=K,n_cos=96,n_phi=4,trace=num,analytic=G,relative=abs(num/G-1)))
    return rows


def test_angular():
    assert max(t['relative'] for t in trace_check()) < 2e-11


def test_central():
    with mp.workdps(28):
        b,c=ss.components('0.5')
        assert abs(b-mp.mpf('0.311640350460356867564855449'))<mp.mpf('1e-26')
        assert abs(c-mp.mpf('-2.202153140544558281433797816'))<mp.mpf('1e-26')


def test_limits():
    with mp.workdps(48):
        x=mp.mpf("1e-22")
        l=mp.log(x)
        z2,z3=mp.zeta(2),mp.zeta(3)
        b,c=ss.components(x)
        assert abs(x*b-(mp.mpf(14)/225-7*l/120)) < mp.mpf('1e-18')
        assert abs(x*c-(7*z2/45-7*l*l/90+1183*l/2700-mp.mpf(7012)/10125))<mp.mpf('1e-18')
        b,c=ss.components(1-x)
        assert abs(b-(-mp.mpf(5)/8+29*z2/60)) < mp.mpf('1e-17')
        assert abs(c-(mp.mpf(499)/180-631*z2/450-53*z3/45)) < mp.mpf('1e-17')


def report():
    data={'order':['Bss','Css'],'color_stripped':['CF*TF*nf','CF*(TF*nf)^2'],
          'measure':'dz, sigma0, a=alpha_s/(2pi), mu=Q','trace_check':trace_check(),
          'closed_dps':60,'quadrature_dps':33,'points':[]}
    with mp.workdps(60):
        for z in POINTS:
            closed=ss.components(z)
            with mp.workdps(33):
                quad=ss.quadrature(z)
                same=ss.components(z)
            row=dict(z=z)
            for key,v in [('closed',closed),('radial',quad)]:
                row[key]=[mp.nstr(a,39 if key=='closed' else 32) for a in v]
            for key,v in [('closed_repeat',same),('radial',quad)]:
                row[key+'_rel_diff']=[mp.nstr(abs(x/y-1),7) for x,y in zip(v,closed)]
                assert max(abs(x/y-1) for x,y in zip(v,closed))<mp.mpf('1e-30')
            data['points'].append(row)
    (ROOT/'results/nlo_ss.json').write_text(json.dumps(data,indent=2)+'\n')


if __name__=='__main__':
    print(trace_check())
    test_angular()
    test_central()
    test_limits()
    print("SS quick checks passed.")
    if "--report" in sys.argv:
        report()
