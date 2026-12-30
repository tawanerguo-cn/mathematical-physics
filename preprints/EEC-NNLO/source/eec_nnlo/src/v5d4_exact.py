"""Exact rho^0 coefficients, fixed-order Laurent arithmetic over Q[zeta2,zeta3]."""
import sympy as s
from math import comb,factorial as fac
R=s.Rational
Z=s.pi**2/6
class Jet(dict):
    # all source factors have order >=-1 and any term has <=3 simple poles.
    def __add__(a,b):
        b=jet(b)
        return Jet({i:a.get(i,0)+b.get(i,0) for i in set(a)|set(b)})
    __radd__=__add__
    def __neg__(a):return Jet({i:-v for i,v in a.items()})
    def __sub__(a,b):return a+(-b)
    def __rsub__(a,b):return b+(-a)
    def __mul__(a,b):
        out=Jet()
        for i,u in a.items():
            for j,v in jet(b).items():
                if i+j<=3:out[i+j]=out.get(i+j,0)+u*v
        return out
    __rmul__=__mul__
    def expr(a):
        x=s.Symbol("rho")
        return sum(s.expand(v)*x**i for i,v in a.items() if i<=0)
def jet(a):return a if isinstance(a,Jet) else Jet({0:s.sympify(a)})
def inv(j,h=1):
    if j==0:return Jet({-1:R(1,h)})
    return Jet({k:R((-h)**k,j**(k+1)) for k in range(4)})
def psi(j,h=1):
    base=Jet({1:Z*h,2:-s.zeta(3)*h*h})
    if j==0:return base-inv(0,h)
    return base+sum(inv(i,h) for i in range(1,j))
def tri(n):
    return Jet({0:Z,1:-2*s.zeta(3)})-sum(inv(i)*inv(i) for i in range(1,n))
def ratprod(j,n,h=1):
    p=jet(1)
    for i in range(j,j+n):p=p*inv(i,h)
    return p
def moment(a,b,c,E):
    d=a+b+c+3
    I=ratprod(c+1,a+b+2)*fac(a)*fac(b)
    u=s.harmonic(a)-psi(d)
    w=-sum(inv(j) for j in range(c+1,d))
    A=ratprod(c+1,b+1)*fac(b)*sum((Z-psi(q+1)*inv(q))*inv(q)*((-1)**j*comb(a,j)) for j in range(a+1) for q in [j+b+c+2])
    B=sum(tri(j+c+2)*inv(j+c+1)*((-1)**j*comb(a+b+1,j)) for j in range(a+b+2))*R(fac(a)*fac(b),fac(a+b+1))
    F=A+B+(u*w-tri(d)-Z)*I
    if E:F+=(u*R(3,2)+w*R(13,12)-R(20,9))*I
    return F
def sd_coeff():
    g=Jet({0:1,2:-Z,3:2*s.zeta(3)})
    D=0;I=0
    for k,i,j,n in [(2,0,0,2),(1,0,2,2),(1,0,3,1),(1,2,0,2),(R(5,2),1,1,1),(R(1,2),1,2,1)]:
        def P(n):
            if not n:return inv(0)
            r=jet(1)
            for l in range(1,n):r=r*Jet({0:l,1:1})
            return r
        y=i+j+n
        u=g*P(i)*P(j)*ratprod(1,y-1,2)*k*fac(n-1)
        v=psi(j)-psi(y,2)
        I+=u;D+=u*v
    return I.expr(),D.expr()
def coeff():
    I,D=sd_coeff()
    F=(moment(1,0,0,False)-sum(moment(*row,True) for row in [(2,0,-1),(0,2,-1),(1,0,0),(0,1,0)]))*2
    return I,D,F.expr()
if __name__=='__main__':
    for v in coeff():print(v)
