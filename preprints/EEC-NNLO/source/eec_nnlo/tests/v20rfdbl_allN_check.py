"""Check full Gram/rotation identities, pinches, and independent linear masters."""
from v20rfdbl import load
import v20rfdbl_recur as r
from v20rfdbl_allN import unshifted,sectors,cauchy,forest,raw_support
from math import prod
import sympy as s
import json,sys

def test_geometry():
    z=load(1,'allN_geometry')
    for name,f in [('unshifted',unshifted),('ind',sectors),('one',forest),('dbl',cauchy),('raw',raw_support)]:
        assert z[name]==json.loads(json.dumps(f()))

def test_rotation():
    x,y,r,t,U,W,E,F,Z,b,i,j=s.symbols('x y r t U W E F Z b i j')
    A=x*y+x*r*U+y*r*E;B=x*y+x*t*W+y*t*F;H=A+B-x*y+r*t*Z
    T=x+y+r+t
    field={x:x*r,r:r*(r+y),U:y*(1-E-U),E:-2*y*E,Z:y*(F-E-Z)}
    def der(p):return s.expand(sum(v*p.diff(k)for k,v in field.items()))
    dA=2*r*A-y*r*(x+y+r)*E
    dB=r*B-r*y*t*F
    dH=r*H+r*A-y*r*T*E
    assert all(not s.expand(der(z)-d)for z,d in [(A,dA),(B,dB),(H,dH),(T,r*(T-t))])
    out=(3*r+y)-2*(1+b)*y+(4+2*b+i)*r+2*b*(r+y)-(5+8*b+i+j)*r*(T-t)/T-4*r+2*y
    c=2+4*b+j;l=5+8*b+i+j
    assert not s.cancel(out-y+c*r-l*r*t/T)

def test_gram():
    x,y,r,t,b,i,j,G,Dx,Dy,Dr,Dt=s.symbols('x y r t b i j G Dx Dy Dr Dt')
    a=2+3*b+i;d=2+3*b+j;l=5+8*b+i+j
    R=G-y-r*t
    dx=x*((1-x)*Dx-y*Dy-r*Dr-t*Dt)
    dy=y*((1-y)*Dy-x*Dx-r*Dr-t*Dt)
    z=x*y*(Dx-Dy)
    gx=2*x*R+dx;gy=2*y*R+dy
    def eq(x,y,a,d,dx,dy):
        return (a*y-d*x)*G+b*x*y*(dx-dy)
    xy=eq(x,y,a,d,Dx,Dy+1)
    xr=eq(x,r,a,1,Dx,Dr+t)+eq(x,t,a,1,Dx,Dt+r)
    yr=eq(y,r,d,1,Dy+1,Dr+t)+eq(y,t,d,1,Dy+1,Dt+r)
    def check(w):assert not s.expand(w.subs(t,1-x-y-r))
    check(xy-(a*y-d*x)*G-b*(z-x*y))
    check(xy+xr-(a-(l+1)*x)*G-b*(x*y+gx))
    check(yr-xy-(d-(l+1)*y)*G-b*(y+y*y+gy))
    check((l+1)*xy+a*(yr-xy)-d*(xy+xr)
          -b*(a*(y+y*y)-(l+1+d)*x*y+a*gy-d*gx+(l+1)*z))
    det=(7+2*i+j)*(8+i+2*j)-(2+i)*(3+j)
    assert all(a>0 for a in s.Poly(det,i,j).coeffs())

def test_pinches():
    Q=r.Q
    Y=[r.angular(n)for n in (2,3,4)]
    for X,D in [((2,3,5,7),(3,4,6,5,8)),((7,3,1,4),(5,2,1,7,4))]:
        x,y,u,v=(Q(t,sum(X))for t in X)
        U,W,E,F,Z=D
        A=x*y+x*u*U+y*u*E;B=x*y+x*v*W+y*v*F;H=A+B-x*y+u*v*Z
        values=(x,y,u,v,A,B,H,E,F)
        def at(m,d=values):return prod(Q(z)**a for z,a in zip(d,m))
        R=r.polynomials()
        q=4*U*W-(1+U-E)**2*W-(1+W-F)**2*U-(U+W-Z)**2+(1+U-E)*(1+W-F)*(U+W-Z)
        assert sum(at(k)*a for k,a in R['R'].items())==-u*u*v*v*q/(x*y)-y-u*v
        assert sum(at(k)*a for k,a in R['V'].items())==y*u*(x+y+u)*E/A+u*y*v*F/B-u*A/H+y*u*E/H
        for z in Y:
            grav=sum(at(k)*a for k,a in r.lower(z).items())
            def p(I,e,m):return at(e)*at(m,D)/(A**I.count(7)*B**I.count(11)*H**I.count(15))
            low=sum(p(I,e,m)*a for (label,I,e,m),a in r.pinches(z).items())
            assert not (grav-low).coeffs()
    assert json.loads(json.dumps(r.test(5)))==load(1,'allN_recur')

def test_projection():
    import v20rfdbl_cutibp as old
    for i,j in ((0,0),(1,0),(0,1)):
        head=old.triple(i,j)
        for p,d in zip(head,r.triple(i,j)):
            for k,sym in enumerate(old.t):
                c=s.cancel(p.expand().coeff(sym))
                n,q=s.fraction(c)
                def conv(z):return r.Rat([r.Q(str(a))for a in s.Poly(z,old.b).all_coeffs()[::-1]],prec=r.prec)
                v=d.get(('S',int(k==1),int(k==2)),r.zero())
                assert not (conv(q)*v-conv(n)).coeffs()

def test_masters():
    for name in ('parallel','sumtop'):
        tab=load(1,name)
        assert not tab['failed_endpoint_checks']
        assert [tab['b'][str(i)]for i in (-2,-1)]==load(1,name+'_residue')
        assert max(load(1,name+'_numeric')[-1]['absolute'])<2.e-8

if __name__=='__main__':
    test_rotation()
    test_gram()
    test_pinches()
    test_projection()
    test_masters()
    if 'short'not in sys.argv:test_geometry()
    print('Verified rotation, Gram, projections, raw pinches, two linear masters and requested geometry checks.')




