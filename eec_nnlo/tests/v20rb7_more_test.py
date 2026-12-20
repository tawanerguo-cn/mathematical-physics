"""Ledger replay and independent integral checks of two extra angular systems."""
from decimal import Decimal
import json
from scipy.special import hyp2f1
from scipy.integrate import quad
from v20rb7_total import summary,load
from v20rb7_twin import C,ctx,inputs
from v20rb7_eqsys import rational
from v20rb7_48red import inner48,reduce48
from v20rb7_skew import Gauss
from v20rb7_329red import check as skew_check

def test_total():
    obj=summary()
    assert len(obj['rows'])==20 and not obj['pending']
    assert obj['records']==25119 and obj['color_blocks']==63
    assert json.loads(json.dumps(obj,default=str))==load('total')
    assert set(obj['rows'])=={0,4,10,26,30,39,48,121,123,133,166,170,230,234,294,296,329,341,357,583}
    assert max(v['M1_relative']for v in obj['rows'].values())<1e-11
    assert max(v['scaled_shift']for v in obj['rows'].values())<1e-11
    for c,row in obj['total'].items():
        assert all(isinstance(w,Decimal) for w in row)

def test_same_corner():
    ctx.prec=275
    h=C('1.043')
    sigs={(0,1,1,0,-1),(3,1,1,1,3),(1,-1,0,1,2),(2,2,1,3,1),(4,1,2,3,5)}
    f,red=rational(h,sigs,136)
    for p,i,j,y,v in sigs:
        calc=sum(z(-1)*a for z,a in zip(red(p,i,j,y,v),f.v.entries()))
        P=2*1.043+1+p
        fun=lambda q:q**(4*1.043+v)*(2-q)**(-P+j)*hyp2f1(i,y,P,-q/(2-q))
        expected=quad(fun,0,1,epsabs=1e-13,epsrel=1e-12)[0]
        assert abs(float(calc.real)-expected)<2e-12

def test_mass_12_with_edge():
    ctx.prec=295
    h=C('1.83')
    P=2*h-1
    nu=4*h;S=2*h-3
    inner=inner48(P,nu,S,118)
    red=reduce48(P,nu,S)
    for k in [(1,0,0,0,0),(1,0,1,0,0),(4,0,0,0,0),(8,0,0,0,0),
              (1,1,0,0,0),(1,3,1,0,0),(1,2,2,0,0),(2,0,0,1,0),
              (3,2,-1,3,1),(6,3,3,2,3)]:
        n,j,i,l,v=k
        p=2*1.83-1+j;b=2*1.83-3+l
        def integrand(r):
            q=r*(1-r)/(1+r*r)
            return r**(n-1)*(1-r)**(4*1.83+v)/(1+r)**(p+i)*hyp2f1(p,1,p+b+1,1/(1+q))/(p+b)
        expected=quad(integrand,0,1,epsabs=1e-14,epsrel=1e-12)[0]
        got=red(*k).value(inner.v)
        assert abs(float(got.real)-expected)<2e-12

def test_skew_gauss():
    skew_check()
    ctx.prec=232
    eta=C('3.62')
    hyper=Gauss(eta)
    for p,i,j in ((0,1,1),(2,4,2),(4,5,5),(1,1,4),(1,-2,3),(2,0,-1)):
        for t in (C('0.22'),C('0.57')):
            P=eta+p
            H=t.hypgeom_2f1(1,1,P)
            got=sum(c*(H if u else 1)*(1-t)**(-k)for (u,k),c in hyper(p,i,j).items())
            assert abs(got-t.hypgeom_2f1(i,j,P))<1e-39

if __name__=='__main__':
    test_total()
    test_same_corner()
    test_mass_12_with_edge()
    test_skew_gauss()
    print('Dual tables and direct integral checks passed.')

