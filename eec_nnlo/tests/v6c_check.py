"""Verify the dual collinear coefficient, the window and the saved C_ant data."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from v6c_summary import *
import sympy as sp

def algebra():
    # C40 after multiplying by -2*t^2, clearing alpha*gamma and pair denominators.
    x,y,z,u,v,t=sp.symbols('x y z u v t')
    A=x+y;G=y+z
    a,c=A*u,G*v
    b=1-a-c
    S=(1-t)*G+t*c
    R=(1-t)*A+t*a
    H=R+S-2*(1-t)*y
    E=(2*y*((1-t)*x+t*a)*((1-t)*z+t*c)
        +(H*(x*c-z*a)+(1-t)*y*b*(z-x))*(S-R)
        -t*y*b*(a+c)*(S+R)+2*b*(y-a-c)*R*S)
    if '--kernel' in sys.argv:
        # Re-read the four archived C40 numerator blocks and cancel their poles
        # before substituting the constrained collinear coordinates.
        from v5c_probe import sources
        f=sources()['sub'].split(' function C40(')[1].split('      C40 =')[0].split('      wt=0d0')[1]
        pieces=''.join(line[6:] for line in f.splitlines()).replace(' ','').split('wt=wt+')[1:]
        assert len(pieces)==4
        sym=sp.symbols('y12 y13 y14 y23 y24 y34 y123 y134 y234')
        sa,sb,sc,sd,se,sf,sr,su,st=sym
        pol=sp.cancel(sum(sp.sympify(k) for k in pieces)*sd*sf*sr*su*st**2)
        vals=((1-t)*x,(1-t)*y,(1-t)*z,t*a,t*b,t*c,R,S,t)
        assert sp.expand((pol.subs(dict(zip(sym,vals)))-(1-t)*t**2*E).subs(y,1-x-z))==0
    q=y/(A*G)
    for p in ({u:0,v:q},{u:q,v:0}):
        assert sp.cancel(E.subs(p).subs(y,1-x-z))==0
    c0=-E.subs({u:0,v:0,t:0})/(2*A*G)
    assert sp.cancel((c0+y*(1+y*y)/(2*A*G)).subs(y,1-x-z))==0
    alpha,gamma=sp.symbols('alpha gamma')
    P=sp.Poly(-E.subs({t:0,u:alpha/A,v:gamma/G})/(2*A*G),alpha,gamma)
    for m,n in [(alpha**2,-1),(gamma**2,-1),(alpha*gamma,-2)]:
        assert sp.cancel(P.coeff_monomial(m)-n)==0
    B,T=sp.symbols('B T')
    h=1+y
    sh=(1/y-y)/2
    M1=2*T/h
    M2=4*(T+sh)/h**3
    M3=(12*T+16*sh+(1/y**2-y**2))/h**5
    L1=2*B/h;L2=4*(B+T-sh)/h**3
    J=2*y/(1-y)*(-(1+y*y)*(L1-y*L2)-(h*h+4*y)*M1+y*(3*h*h+4*y)*M2-2*y*y*h*h*M3)
    H=2*y**2-8*y+20/h-4/h**2-16
    W=6*y-20+40/h-4/h**2+8/h**3+4/(y-1)
    assert sp.cancel(J-4*y-(sp.diff(H,y)+22/h+2/(y-1))*B-(W+H*(1-y)/(y*h))*T)==0

def check():
    algebra()
    raw=read()
    rows,r=report(raw)
    stored=json.loads((OUT/'v6c.json').read_text())
    np.testing.assert_allclose(r['coefficients'],stored['coefficients'],atol=1e-11)
    np.testing.assert_allclose(r['direct'],stored['direct'],atol=1e-9)
    csvrows=list(csv.DictReader((OUT/'v6c.csv').open()))
    np.testing.assert_allclose([float(x['C_ant']) for x in csvrows],[v[2] for v in rows],atol=1e-10)
    for key,a in r['aux'].items():
        x,e=a['volume']
        assert abs(x-(1/12 if key.startswith('RV') else 1/144))<6*e
        assert a['replay']>0
    assert abs(r['coefficients'][0]-2.590585106215025)<1e-10
    assert abs(r['legacy']['old_model_su3'][0]-3.249315406816957)<1e-9
    assert r['vv_72_to_96']<1e-7
    assert np.max(abs(np.array(r['projections']['17']['excess_lp']))/r['projections']['17']['paired_se'])<3
    mp.dps=36
    assert abs(3*total()/16-mp.mpf(stored['dual']['log2_I0']))<mp.mpf('1e-32')
    for z,q in zip(Z,stored['dual']['density_J']):
        x=mp.mpf(str(z))
        assert abs(density(x)-direct(x))<mp.mpf('1e-30')
        assert abs(density(x)-mp.mpf(q))<mp.mpf('1e-30')
    if '--kernel' in sys.argv:
        for n in (4,5):
            x=block(n,95,3)
            L=calc(n,x,order=-28)
            Q=calc(n,x,'q',order=-28)
            np.testing.assert_allclose(L,Q,rtol=2e-8,atol=1e-7)
            np.testing.assert_allclose(calc(n,x,order=17),L[:,:20],rtol=1e-12,atol=1e-10)
    print('v6c OK: exact collinear algebra, nine dilogarithms, archive, Legendre windows, historical shifts')
if __name__=='__main__':check()
