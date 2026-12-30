"""Algebraic and numerical checks independent of the integer shift reduction."""
import json,sys
from mpmath import mp
from v20rvjet_join import join,read
import v20rvjet_exact as ex
from v20rvjet_cont import *
import sympy as s
def test_join():
    out=join()
    assert json.loads(json.dumps(out))==read('v20rvjet_exact_FFf')
    new=out['K3q3_excluding_PS_SS_virtual']
    assert new[-2]=='97/18'and new[-3]=='0'
def test_known_vertex():
    e=s.Symbol('e')
    ref=read('v20end_barnes')['FFf']
    old=s.expand(sum(s.sympify(ref[k])for k in ('PS_virtual','SS_virtual')))
    result=finish(ex.basic('line',(0,1,3)))
    for p in range(-6,2):
        assert s.expand(16*sign(p)*result.get(p,0)-old.coeff(e,p))==0
def test_lambda():
    # b=1/4 and lambda=w^8 make the two branches regular in w.
    with mp.workdps(42):
        t=mp.mpf(47)/100;u=mp.mpf(8)/25
        r=t*(1-u)/(1-t*u);x=mp.mpf(1)/4
        X,W=mp.gauss_quadrature(80,'legendre')
        pts=[(((l+1)/2)**8,4*w*((l+1)/2)**7)for l,w in zip(X,W)]
        def H(z,a,y):
            return -(y-a)/a*mp.hyp2f1(1,y,1+a,z)+(y-a)*mp.beta(y-a,a)*z**(-a)*(1-z)**(a-y)
        def f(v):return (1-t*v)**x
        def inte(g):return mp.fsum(w*g(v) for v,w in pts)
        def h(v):return H(r*v,-x,x)
        V0=[1,f(1),h(1)*f(1),-x*t*inte(lambda v:h(v)*f(v)/(1-t*v)),
            -x*r*inte(lambda v:h(v)*f(v)/(1-r*v)),-x*r*inte(lambda v:f(v)/(1-r*v))]
        def poly0(z):return mp.fsum(mp.mpf(str(c))*x**j for j,c in enumerate(z.coeffs()))
        def evaluate(D):
            return mp.fsum(poly0(w.u)/poly0(w.v)*V0[k]*mp.fprod(v**i for i,v in zip(p,(t,1-t,u,1-u,1-t*u))) for (p,k),w in D.items())
        for A,l,m in [(0,1,1),(1,1,2),(1,1,3),(1,2,1),(1,3,1),(1,2,2)]:
            a=A-x
            ref=inte(lambda v:v**(l-1)*(1-v)**(m-1)*(1-t*v)**(-a)*H(r*v,a,l+m-a))
            assert abs(evaluate(lam(A,l,m))-ref)<mp.mpf('1e-26'),(A,l,m,evaluate(lam(A,l,m)),ref)
def test_flatness():
    # Curvature test on all five-letter lambda residues.
    T,V,U,W,X=xp(True)
    t,u=s.symbols('t u')
    Dt=T/t+V/(t-1)-X*u/(1-t*u)
    Du=U/u+W/(u-1)-X*t/(1-t*u)
    assert (Dt*Du-Du*Dt).applyfunc(s.cancel).is_zero_matrix
    assert (s.diff(Dt,u)-s.diff(Du,t)).applyfunc(s.cancel).is_zero_matrix
def recalculate():
    for tag in ('line','rotate','mixed','eik'):
        ref=read('v20rvjet_exact_'+tag)
        y=finish(getattr(ex,tag)(),True)
        assert all(s.expand(y.get(p,0)-s.sympify(ref.get(str(p),0)))==0 for p in range(-6,2))
if __name__=='__main__':
    test_flatness()
    test_lambda()
    test_join()
    test_known_vertex()
    if '--recompute'in sys.argv:recalculate()
    print('v20rvjet exact FFf checks passed')
