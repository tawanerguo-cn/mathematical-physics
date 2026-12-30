"""Exact secondary-secondary angular average, polynomial reduction, and Hermite check.
SymPy only. See derivations/nlo_ss.md.
"""
from pathlib import Path
from hashlib import sha256
import json
import sympy as sp

K,s,u,w,J,z,r,L,B,X=sp.symbols('K s u w J z r L B X')
D=sp.Symbol('D')
V=K**2-4*u
S=1-K+u
A=K-B
Y=D-X
G=sp.Rational(3,4)*((A*B-u)*(1/B**2+1/A**2)+(2*(2+u)*S+X**2+Y**2)/(A*B)-(X/B-Y/A)**2/u)
beta=(K-2*u)/V
EX=D*(sp.Rational(1,2)-beta*(K/2-B))
EX2=EX**2+S*u*(1-w)/2*(1-(K-2*B)**2/V)
# First average at fixed B
g=sp.Poly(G,X)
phi=sp.cancel(sp.cancel(g.nth(0)+g.nth(1)*EX+g.nth(2)*EX2).subs(D**2,w*V))
# Integrand symmetric under B <-> K-B. It is a constant plus two pairs of poles.
assert sp.cancel(phi-phi.subs(B,K-B))==0
b2=sp.cancel((phi*B**2).cancel().subs(B,0))
b1=sp.cancel(sp.diff((phi*B**2).cancel(),B).subs(B,0))
b0=sp.cancel(phi-b2*(1/A**2+1/B**2)-b1*(1/A+1/B))
assert B not in b0.free_symbols
avg=sp.cancel(b0+2*b2/u+2*b1*J)
assert sp.cancel(avg.subs(w,sp.Rational(1,3))-(2*K*J-4+4*(1+u)*S*J/K))==0
assert sp.diff(avg,w,2)==0
# Integrate K in closed form.
P=sp.Poly(sp.cancel(K**3*avg.subs({u:K**2*(1-r**2)/4,J:L/(K*r),w:(r*r-1+z)/(z*r*r)})),K)
assert P.degree()==5 and P.nth(0)==0
def rational_coeff(is_c):
    out=sp.S.Zero
    for n in range(2,7):
        factor=-sp.Rational(4,3)*(L+sp.Rational(5,3)+sp.Rational(2,n)) if is_c else 1
        out+=P.nth(n-1)*(2/(1+r))**n/n*factor
    return sp.Poly(sp.cancel(out*(1-r*r)*r/(12*z**2)),L)


def hermite(R):
    """R(r)=D_op f + a + b/(r+1) + m/(r-1), D_op f=(r^2+z-1)f'+rf."""
    part=sp.apart(sp.cancel(R),r)
    f=sp.S.Zero
    for h in [0,-1,1]:
        for j in [3,2,1]:
            c=part.expand().coeff(r,-j-1) if h==0 else part.coeff((r-h)**(-j-1))
            d=sp.factor(-c/(j*(h*h+z-1)))
            term=d/(r-h)**j
            f+=term
            part=sp.apart(sp.cancel(part-((r*r+z-1)*sp.diff(term,r)+r*term)),r)
    b=sp.factor(((r+1)*part).cancel().subs(r,-1))
    m=sp.factor(((r-1)*part).cancel().subs(r,1))
    a=sp.factor(part-b/(r+1)-m/(r-1))
    assert not a.has(r)
    assert sp.cancel(R-(r*r+z-1)*sp.diff(f,r)-r*f-a-b/(r+1)-m/(r-1))==0
    return f,a,b,m


def pack(y):
    n,d=sp.fraction(sp.cancel(y))
    ds=sp.Poly(d,z).terms()
    assert len(ds)==1
    return [[int(a) for a in sp.Poly(n,z).all_coeffs()],int(ds[0][1]),ds[0][0][0]]


def reduce(poly):
    out=[]
    carry=sp.S.Zero
    boundary=sp.S.Zero
    for j in range(poly.degree(),-1,-1):
        f,a,b,m=hermite(poly.nth(j)+carry)
        assert sp.cancel(m-(j+1)*z*boundary)==0
        boundary=sp.factor(f.subs(r,1))
        print(j," f1 =",boundary," a =",a," b =",b," m =",m)
        out.append([pack(v) for v in [boundary,a,b,m]])
        carry=-j*(r*r-1+z)*f*2/(1-r*r)
    return out[::-1]


result={name:reduce(rational_coeff(name=="C")) for name in ["B","C"]}
op=Path(__file__).with_name("nlo_ss_coeffs.json")
op.write_text(json.dumps(result,sort_keys=True,separators=(',',':'))+'\n')
print("Saved",op.name,sha256(op.read_bytes()).hexdigest())

# Exact expansion at z=0 of the final answer. l=log z, Z=zeta(2).
l,Z=sp.symbols("l Z")
H=sp.harmonic
def li(x,k):
    return sum(x**n/n**k for n in range(1,19))
def nielsen(x):
    return sum(x**n*H(n-1)/n**2 for n in range(1,19))
s=sp.symbols("s")
h=-li(s**2,1)
d=li(s**2,2)
delta=li(s,2)-li(-s,2)
j0=(li(s,1)-li(-s,1))/2
T=[1,h/2-l,l*l-l*h-2*Z]
Js=[j0,delta-l*j0,l*l*j0-2*l*delta+4*(li(s,3)-li(-s,3)-nielsen(s)+nielsen(-s))-2*(Z-d)*j0]
Ks=[-h/2,d+l*h/2,-l*l*h/2-2*l*d+4*li(s**2,3)+(Z-d)*h-2*nielsen(s**2)]

for name,rows in result.items():
    col=sp.S.Zero
    for j,row in enumerate(rows):
        ff,aa,bb=[sp.Poly(c,z).as_expr()/(d0*z**n) for c,d0,n in row[:3]]
        col+=(ff*T[j]+aa*Js[j]/s+bb*Ks[j]/z).subs(z,s**2)
    poly=sp.Poly(sp.cancel(col*s**8),s)
    assert all(poly.nth(j)==0 for j in range(6))
    print(name,"collinear",[(i,sp.collect(poly.nth(8+2*i),l)) for i in range(-1,3)])
