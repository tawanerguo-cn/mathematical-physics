"""Exact integration of the PS helicity-dependent kernel over lambda in (0,1).
The coefficients are for (4/3)*PS as in bubbles.cpp, before outer phase space.
"""
from mpmath import mp

def rational(A,U,r,K,H):
    """Arguments K=t+y=U+W, H=K**2-4*U*r. Returns (C,B,D).

    (4/3) integral_0^1 dlam lam^(nu-1) PS = C(nu)*K_nu + B(nu)*K_{nu+1} + D(nu)
    through O(nu). C[0:3] multiply 1,nu,nu**2. B[0:2] multiply 1,nu.
    D[0:3] multiply 1/nu,1,nu. Inputs may be symbolic.
    """
    W=K-U
    J=K*U+2*K*r-2*U**2-5*U*r
    C=[(4*(-2*K*r+U**2*r**2+U*r+2*r**2+1)-4*A+2*A**2*(2*r**2-2*r+1))/A,
       (-2*H*(H-10*K*r+8*U*r+12*r**2)+2*A*H*(-K+4*r)-A**2*(H+4*U**2*r**2))/(A*H),
       (4*H*r*(-K+2*r)+4*A**2*U**2*r**2)/(A*H)]
    B=[4*r*(U*r+1)-4*A*r**2*(H-K*U+2*U*r)/H,
       (2*H**2*(K-2*r+A)+A**2*(H*K+4*U**2*r**2*(K-2*r)))/(A*H*U)]
    D=[-2*(2*U*r-U-2*r+2)/A,
       (2*H*(J-H)-2*A*H*(K+2*U*r)+A**2*(-H+4*U*r**2*W))/(A*H*U),
       (-2*H*J+4*A*H*U*r-4*A**2*U*r**2*W)/(A*H*U)]
    return C,B,D

def masters(U,r,K,H):
    """Laurent data K_nu[nu^-1,1,nu], K_{nu+1}[1,nu]. Real physical region."""
    v=mp.sqrt(H)
    a=(K+v)/2
    c=U/a
    X,Y=v/a, 1-r/a
    if not 0<Y<X<1:
        raise ValueError("Check open kinematics or increase precision.")
    lx,ly=mp.log1p(-X),mp.log1p(-Y)
    l=mp.log(c)
    Li=lambda x: mp.polylog(2,x)
    F=-lx*mp.log1p(-Y/X)+Li(-Y*(1-X)/(X-Y))-Li(-Y/(X-Y))
    d=Li(X)
    return ([1/U,(l-ly)/U,(l*l/2+d-2*Li(Y)-l*ly-ly*ly/2+lx*ly+F)/U],
            [-lx/v,(-l*lx-d+F+lx*lx/2)/v])

def integrated(t,z,r):
    """Return residue, finite and linear parts of int lambda^(nu-1) PS, without (A*r)^nu."""
    t,z,r=map(mp.mpf,(t,z,r))
    if not all(0<x<1 for x in (t,z,r)): raise ValueError("Open region required.")
    A=1-t
    U=A*z*t/(1-z*t)
    K=t+A*r/(1-z*t)
    H=K*K-4*U*r
    c,b,d=rational(A,U,r,K,H)
    k,j=masters(U,r,K,H)
    return tuple(mp.mpf(3)/4*(d[i]+sum(c[p]*k[i-p] for p in range(i+1))
                              +sum(b[p]*j[i-1-p] for p in range(i))) for i in range(3))

def finite(t,z,r):
    """Return B_f, C_ff PS densities including Jacobian, for dt dr."""
    t,z,r=map(mp.mpf,(t,z,r))
    g,h,k=integrated(t,z,r)
    L=mp.log((1-t)*r)-mp.mpf(5)/3
    jac=2*t*t*(1-t)**2*r/(1-z*t)**3
    return (jac*2/3*(h+L*g), jac*4/9*(2*k+2*L*h+(L*L-mp.pi**2/3)*g))
