"""Polarized vector decay to q qbar g at rest, coefficient of a C_F.
The pair density uses dOmega_n dOmega_m/(4*pi)^2 on the open angle.
See derivations/polar_tree.md. Set mpmath.mp.dps or use as a scalar check.
"""
from mpmath import mp


def _coefficients(w,v):
    # Minus eigenvalue in units 3/2 and the bounded spin correction.
    if w < mp.mpf('0.25'):
        kmax=int(mp.ceil((mp.dps+7)/(-mp.log10(w))))+2
        d=r=mp.zero
        for k in range(kmax,-1,-1):
            d=d*w+mp.mpf(k*k+15*k+32)/((k+3)*(k+4)*(k+5))
            r=r*w+mp.mpf(8*(k+1))/((k+2)*(k+3)*(k+4))
        d+=mp.mpf('0.75')/w
    else:
        L=mp.log(v)
        d=(w*(9-15*w/2-w*w)+(9-12*w+2*w*w)*L)/w**5
        r=2*(w*(6-5*w)+2*v*(3-w)*L)/w**4
    a=(d-r)/v
    return a,r,d


def _evaluate(x,side):
    """side=0 takes x=w. side=1 takes x=1-w without subtractive loss."""
    with mp.extradps(12+(len(x) if isinstance(x,str) else 0)):
        x=mp.mpf(x)
        if side not in (0,1) or not 0<x<1:
            raise ValueError("side in (0,1) and 0 < distance < 1 required")
        w,v=(x,1-x) if side==0 else (1-x,x)
        a,r,d=_coefficients(w,v)
        p=w*a-r
        e=(3*p/2,3*d/2,3*a/2)
        longitudinal=v*e[0]+w*e[1]
    return tuple(+q for q in (a,r,*e,longitudinal))


def eigen(w,side=0):
    """T_+, T_-, T_out, in the bisector/difference/normal basis."""
    return _evaluate(w,side)[2:5]


def AR(w,side=0):
    """Unpolarized A/C_F and bounded R in T=A*(G(n)+G(m))/2+3R*(P_- - P_+)/2."""
    return _evaluate(w,side)[:2]


def longitudinal(w,side=0):
    """n_a T^ab n_b. Azimuthal average is trivial in this projection."""
    return _evaluate(w,side)[5]


def tensor(n,m,*,bounded=False):
    """Cartesian tensor, or T - A*(G(n)+G(m))/2 if bounded=True."""
    n,m=mp.matrix(n),mp.matrix(m)
    if n.rows!=3 or m.rows!=3 or n.cols!=1 or m.cols!=1:
        raise ValueError("two real 3-vectors required")
    if max(abs(mp.norm(n)-1),abs(mp.norm(m)-1))>max(100*mp.eps,mp.mpf('1e-14')):
        raise ValueError("unit vectors required")
    u,t=n+m,n-m
    v,w=mp.fdot(u,u)/4,mp.fdot(t,t)/4
    if not v>0 or not w>0:
        raise ValueError("collinear directions have no unique bisector basis")
    a,r=AR(w) if w<v else AR(v,1)
    B=(t*t.T/w-u*u.T/v)*(3*r/8)
    if bounded:return B
    return B+(2*mp.eye(3)-n*n.T-m*m.T)*(3*a/4)


def azimuthal(w,side=0,*,subtracted=True):
    """Coefficients of I-nn and nn in the mean at fixed n.
    Default subtracts A*G(n) before averaging, both ends integrable.
    """
    a,_,_,_,_,l=_evaluate(w,side)
    return (-l/2 if subtracted else (3*a-l)/2),l


def w_moment(*,normalized=True):
    """Fixed n: coefficients of I-nn and nn after integrating w*<T>.
    normalized=True divides the decay by its inclusive width to first order.
    False includes the virtual correction in the Born-normalized quantity.
    """
    return (-mp.mpf(9)/8 if normalized else mp.zero),mp.mpf(9)/4


def fixed_axis(w,side=0):
    """(A, L, M) in T = A G(n) + L(nn-tt) + M(nt+tn).
    t is the unit direction from n towards m in the great-circle plane.
    """
    with mp.extradps(10+(len(w) if isinstance(w,str) else 0)):
        x=mp.mpf(w)
        a,r,p,d,_,l=_evaluate(x,side)
        m=mp.sqrt(x*(1-x))*(p-d)
    return +a,+l,+m


def local(w,value,front,back,side=0):
    """Subtracted integrand in the (n,t,normal) basis, excluding contacts.
    The transverse companion t rotates with the azimuth. Convert to a common
    Cartesian basis before integrating. Add contacts() once after integration.
    """
    a,l,m=fixed_axis(w,side)
    x=mp.mpf(w)
    v,y=(1-x,x) if side==0 else (x,1-x)
    s=3*a*(v*(value-front)+y*(value-back))/2
    return mp.matrix([[l*value,m*value,0],[m*value,s-l*value,0],[0,0,s]])


def contacts(front,back,*,normalized=True):
    """Coefficients of I-nn and nn to add to the integral of local()."""
    return (-front/2+(0 if normalized else mp.mpf(9)/8*(front+back)),front)
