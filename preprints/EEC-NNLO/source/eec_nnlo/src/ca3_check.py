"""Independent early-stage integrals to test ca3 analytically integrated terms."""
from functools import lru_cache
from pathlib import Path
from mpmath import mp
import json
from ca3 import pp_angular,ss_angular

@lru_cache(None)
def poles():
    import sympy as s
    file=Path(__file__).resolve().parents[1]/"data/ca3_poles.json"
    return s.lambdify(s.symbols('x y g'),list(map(s.sympify,json.loads(file.read_text()))), 'mpmath')

def ps_angular(x,y,z):
    g=z*x*y
    V=1-x
    n=y-g
    v=g*(V-n)/(n*(x-g))
    L=x+y
    a=g*V/n;b=L-a;r=g/n;c=r*(1-y)
    B=2*g-a*L
    C=mp.sqrt(L*L-4*g)
    r2,r1,rp,rr,r0,s2,s1,sp,sr,ss,q2,q1,qp,qr,q0=poles()(x,y,g)
    pole=r1-s1+q1/a-q2*B/a**3
    # FP at t=0,1 before adding the Mellin scale ln n.
    J1=mp.log(a*a/g)/a
    J2=(-b+B/a-B*J1)/a**2
    Jp=-mp.log(b*b/g)/b
    Jr=-mp.log(y)/c
    J0=mp.log((L+C)/(L-C))/C
    reg=(r0-r2+s2*(2/v-1)-2*s1*mp.log(v)-2*sp*mp.log1p(-v)+sr*mp.log(r*(1+r)/(r+v)**2)
        +q2*J2+q1*J1+qp*Jp+qr*Jr+q0*J0)
    fac=(x*y/n)**2/12
    return fac*(reg+pole*mp.log(n)),fac*pole

def direct(z,order):
    """Gauss-Legendre, finite PP plus-distribution, unweighted PS/SS angular formulas."""
    from scipy.special import roots_legendre
    if order<0:
        h=mp.mpf('3.28')/(-order)
        rule=[]
        for i in range(order,-order+1):
            u=mp.pi*mp.sinh(h*i)/2
            rule.append(((1+mp.tanh(u))/2,h*mp.pi*mp.cosh(h*i)/(4*mp.cosh(u)**2)))
    else:
        a,w=roots_legendre(order)
        rule=[(mp.sin((1+mp.mpf(k))*mp.pi/4)**2,v*mp.pi*mp.sin((1+mp.mpf(k))*mp.pi/2)/4) for k,v in zip(a,w)]
    pp=ss=ps=pole=mp.zero
    for x,dx in rule:
        V=1-x;u=1-z*x;Y=V/u
        p=-x*x*Y*Y*(x*x+Y*Y)/(6*u*(1-Y)*V)
        pp+=p*mp.log(V)*dx
        pole+=p*dx
        for t,dt in rule:
            y=Y*(1-t)
            weight=(x*y)**2*Y/2
            pp+=(weight*pp_angular(x,y,z)-p/t)*dt*dx
            ss+=weight*ss_angular(x,y,z)*dt*dx
            a,b=ps_angular(x,y,z)
            ps+=2*Y*a*dt*dx
            pole+=2*Y*b*dt*dx
    return pp,ps,ss,-pole/2
