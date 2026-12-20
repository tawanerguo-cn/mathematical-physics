"""Bare fermionic transverse gg current. PP is the f^nu finite part, SS is finite.
All entries in units a_s^3 C_F C_A T_F n_f. See derivations/ca3.md.
"""
from mpmath import mp

def pp_ss(z):
    with mp.extradps(15 + (len(z) if isinstance(z,str) else 0)):
        z=mp.mpf(z)
        if not 0<z<1: raise ValueError("0 < z < 1 required")
        with mp.extradps(int(mp.ceil(-5*mp.log10(z)-mp.log10(1-z)))):
            N,Z=mp.log1p(-z),mp.log(z)
            D=mp.polylog(2,z)
            S=mp.zeta(3)+N*N*Z/2+N*mp.polylog(2,1-z)-mp.polylog(3,1-z)
            ss=((8*z-64)*D*z+24*N*N*z*(1-z)+28*Z*z*(N*(z-2)-2*z)+N*(86*z*z-200*z+90)-91*z*z+90*z)/(144*z**5)
            pp=((z-3)*(z-1)*z*(72*D*N+12*N**3+144*S)-6*D*(40*z**3-36*z*z-12*z+16)-12*N*N*(10*z**3-9*z*z-3*z+4)+2*N*(57*z**3-372*z*z+273*z+20)-z*(561*z*z-566*z-136))/(72*z**5*(z-1))
    return +pp,+ss

def pp_angular(x,y,z):
    U,V=1-y,1-x
    f=1-x-y+z*x*y
    B,H=U-f,V-f
    K=2*B*H+(B+H)*f
    A=B*(U*f-2*V)
    D=H*(V*f-2*U)
    C=-B*U*f-4*B*H-2*B*f-H*V*f-2*H*f
    R=(U*V-f)/(B*H)
    return ((A+D)*(1-2*R)+C-2*K*mp.log(R))/(6*U*V*f*f)

def ss_angular(x,y,z):
    g=z*x*y
    L=x+y
    d=mp.sqrt(L*L-4*g)
    def T(x,y):
        return (g*(1-y)/y*mp.log((x-g)**2/(g*(1-y)**2))+(2-g/x)*mp.log((x*(L-g)-g)**2/(g*(x-g)**2))
           -(2-g*L/(x*y))*mp.log((x*y-g)/(x-g)**2))
    return (4*g-2*(g*L-4*g+2*L)*mp.log((L+d)/(L-d))/d+T(x,y)+T(y,x))/(6*g*g)

def regular(z):
    F,Z=mp.log1p(-z),mp.log(z)
    Li,Z2=mp.polylog(2,z),mp.zeta(2)
    return (-F*Z*(5*z*z-2*z+9)/(24*z**5)+Z*(9*z*z-13*z+18)/(48*z**4*(z-1))
          +F*F*(6*z*z+19*z-23)/(24*z**5)-F*Z2*(z-2)/(6*z**4)
          +F*(21*z**3-15*z*z+24*z-22)/(36*z**5*(z-1))+Li*(z*z+21*z-32)/(12*z**5)
          +Z2/(3*z**3)-(51*z*z-454*z+472)/(144*z**4*(z-1)))

def ps(z):
    """PS finite part including the two primary legs and both gluon choices."""
    try: from .ca3_gpl import pure
    except ImportError: from ca3_gpl import pure
    digits=mp.dps
    with mp.extradps(15+(len(z) if isinstance(z,str) else 0)):
        z=mp.mpf(z)
        if not 0<z<1:raise ValueError("0 < z < 1 required")
        guard=int(mp.ceil(-mp.log10(min(z,1-z))))
        nmax=int(mp.ceil((digits+12+7*guard)*mp.log(10)/mp.log(2)))
        with mp.extradps(10*guard):
            v=pure(z,nmax)
            if abs(v.imag)>mp.power(10,-digits):
                raise ArithmeticError("Imaginary remainder in PS")
            ans=2*(regular(z)+v.real)
    return +ans

def born(z):
    """A/C_F, per dz."""
    return (3-2*z)/(2*z**5*(1-z))*(3*z*(2-3*z)+2*(2*z*z-6*z+3)*mp.log1p(-z))

def components(z):
    """PP, PS, SS (Mellin FP), A0/6, and finite term after subtracting A_eps/(6 eps)."""
    with mp.extradps(10+(len(z) if isinstance(z,str) else 0)):
        z=mp.mpf(z)
        if not 0<z<1:raise ValueError("0 < z < 1 required")
        pp,ss=pp_ss(z)
        sp=ps(z)
        with mp.extradps(int(mp.ceil(-6*mp.log10(z)))):
            A=born(z)
            out=pp+sp+ss+19*A/18
    return +pp,+sp,+ss,+(A/6),+out

def laurent(z):
    """Bare vertex subset in CDR. Coefficients of 1/eps and eps^0 at mu=Q."""
    from ibp_three import tree_epsilon
    *_,pole,subtracted=components(z)
    with mp.extradps(8):
        finite=subtracted+tree_epsilon(z,1)[1]/6
    return pole,+finite
