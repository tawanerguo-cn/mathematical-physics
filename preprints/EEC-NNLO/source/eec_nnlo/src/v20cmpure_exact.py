"""Algebraic angular coefficients of the same-fermion orbit. No fit."""
from v20edgeB2 import s,z,X,Y,P,Q,U,Z2,Z3,Z4,integrate
from v20cmpure import save
from math import prod
eta=s.Symbol('eta')
def beta():
    e=eta;u=1-Z2*e**2
    v=u/(1+2*e)*(1/((1+e)*(2+e))-1/(2*(2+e)))
    for j in (0,2):
        r=prod((i+e)/(i+2*e)for i in range(1,1+j))*prod(i/(i+e)for i in range(1,3-j))
        g=sum(e**k*(-1)**(k+1)*((1-2**k)*(s.zeta(k+1)-s.harmonic(j,k+1))
              +s.zeta(k+1)-s.harmonic(2-j,k+1))for k in range(1,4))
        v+=u*r*g/e**2
    v=s.cancel(v)
    return tuple(s.expand(s.diff(v,e,k).subs(e,0))for k in range(2))
def log_angular():
    l=1-z
    B=Z2-P-X*Y  # Li2(z)
    Li2=-B-Y**2/2  # Li2(-z/(1-z))
    Li3=Z3-U-Q+Z2*Y-X*Y**2/2+Y**3/6
    # M0 and M1 are the moments of Li2(-z v/(1-z)) in v.
    M0=Li2-Y/z-1
    M1=Li2/2-(1-l**2/z**2)*Y/4-s.Rational(1,8)+l/(4*z)
    tri=integrate((1+l*l)/z*Y*(Y**2/2+2*B))
    cross=-2*integrate(Y/z)*integrate(l**2*Y/z)
    mixed=-integrate(((1+l*l)*Li3-2*M0+M1)/z)
    bubble=integrate((3-z)*Y/2+(1-z*z+2*z*z*X)/(4*l)+2*(-l*Y+l+B-Z2)-z*Y+z/2)
    return tuple(map(s.expand,(tri,cross,mixed,bubble)))
def values():
    v,w=beta()
    parts=log_angular()
    return s.expand(2*v),s.expand(2*(w+sum(parts)))
if __name__=='__main__':
    r=values()
    out=dict(d=list(map(str,r)),decimals=[str(t.evalf(45))for t in r],
             half_beta=list(map(str,beta())),half_log_t=list(map(str,log_angular())))
    print(out,flush=True)
    save('exact',out)

