"""Fixed-u primary radiation. Open phase space, Q^2=1, a=alpha_s/(2 pi).

No extension to u=0. Born and P2 do not include the trace divisor or couplings.
QCD colour C_F^2 T_F n_f is removed in the subtracted densities.  See
derivations/primary_sub.md for the matched two-leg form-factor convention.
"""
from functools import lru_cache
import numpy as np
from scipy.special import gamma
from abrr_tree import dot, ROOT
from abrr_wick import matrix, TAU


def antenna(x, y, eps=0.0):
    """S A_3^0. Multiply by 2/S for raw abrr_tree amplitude squares."""
    return 2*(1-x-y)/(x*y)+(1-eps)*(x/y+y/x)-2*eps


def integrated(eps, S, mu2=1.):
    """a C_F removed, includes CDR two-body normalization. Start at eps<0."""
    e=eps
    return ((mu2/S)**e*np.exp(np.euler_gamma*e)*gamma(1-e)**2/gamma(3-3*e)
            *(4-12*e+10*e**2-4*e**3)/e**2)


def born_coefficients(A, B, u, S, D=4, Q2=1.0):
    """-gH and H(nn) coefficients 1, (n.q)^2, (n.q)(n.qbar), (n.qbar)^2."""
    d=D-2
    ab=A*B
    h=2*d*(A+B)**2*(ab-Q2*u)/ab**2+8*(((Q2+u)*S+Q2*u)/ab-1)
    return (d*h, h-8*Q2*S/ab, 8*d*(Q2/A**2-u/ab),
            -16*(d*(Q2+u)-2*u)/ab, 8*d*(Q2/B**2-u/ab))


def born(p4, D=4):
    """Unsymmetrized daughters with arbitrary polarization, massless, Q^2=1."""
    a,b,c,d=p4.transpose(1,0,2)
    k=c+d
    u=dot(k,k)
    n=(c-d)/np.sqrt(u)[:,None]
    h,t,r,s,v=born_coefficients(2*dot(a,k)+u,2*dot(b,k)+u,u,2*dot(a,b),D)
    x,y=dot(n,a),dot(n,b)
    return 2/u*(h-t-r*x*x-s*x*y-v*y*y)


def recoil(p5):
    """p5=(q,qbar,Q,Qbar,g) -> mapped (q,qbar,Q,Qbar), all final."""
    a,b,c,d,k=p5.transpose(1,0,2)
    P=a+b+k
    x=2*dot(a,k)/dot(P,P)
    bt=b/(1-x[:,None])
    return np.stack([P-bt,bt,c,d],axis=1)


def _validate(u, z):
    if not np.all((0 < u) & (u < 1)):
        raise ValueError('fixed positive virtuality 0 < u < 1 required')
    if z is not None and not np.all((4*u/(1+u)**2 < z) & (z < 1)):
        raise ValueError('SS kinematics require 4u/(1+u)^2 < z < 1')


def four(v, u, z=None):
    """p4, measure dPi4/du and invariants. If z given insert only SS weight."""
    _validate(u,z)
    r,t,a,b=v.T[:4]
    smax=1+u-2*np.sqrt(u if z is None else u/z)
    S=smax*(r if z is None else r*(2-r))
    E=(1+u-S)/2
    k=np.sqrt((E-np.sqrt(u))*(E+np.sqrt(u)))
    jac=2*k*smax
    # K=(E,0,0,k) and P=(1-E,0,0,-k). Polar angle of mapped q in P rest.
    ct=2*t-1
    st=2*np.sqrt(t*(1-t))
    zero=np.zeros_like(t)
    arr=lambda *x:np.stack(x,axis=1)
    q=arr(1-E-k*ct,np.sqrt(S)*st,zero,(1-E)*ct-k)/2
    qb=arr(1-E+k*ct,-np.sqrt(S)*st,zero,-(1-E)*ct-k)/2
    if z is None:
        mu=2*a-1
        sint=2*np.sqrt(a*(1-a))
    else:
        # Average of both roots reduces to the positive root by daughter exchange.
        mu=(1-r)*np.sqrt(.5*smax*(E+np.sqrt(u/z)))/k
        sint=np.sqrt(u*(1-z)/z)/k
        jac*=2*(1-r)*u/(2*z)*u/(2*k*k*mu*z*z)
    rad=np.sqrt(u)*sint
    h=arr(E+k*mu,rad*np.cos(2*np.pi*b),rad*np.sin(2*np.pi*b),k+E*mu)/2
    hb=arr(E,zero,zero,k)-h
    return np.stack([q,qb,h,hb],axis=1),jac,(S,k,E,ct,st)


def kin(v,u,z=None):
    """Return p5,p4,j4,jrad in unit cube. jrad=S*rho, no coupling or spin factors."""
    p4,j4,(S,k,E,ct,st)=four(v,u,z)
    a,b,c,d=p4.transpose(1,0,2)
    rho,beta,ang=v.T[4:7]
    x=rho*beta
    y=rho*(1-beta)
    l=(1-rho)/(1-x)
    r=y/(1-x)
    w=np.sqrt(S*x*l*r)
    co=w*np.cos(2*np.pi*ang)
    si=w*np.sin(2*np.pi*ang)
    ku=np.stack([k*st*co/np.sqrt(S),ct*co,si,-(1-E)*st*co/np.sqrt(S)],axis=1)
    p1=l[:,None]*a+(x*r)[:,None]*b+ku
    p2=(1-x)[:,None]*b
    g=r[:,None]*a+(x*l)[:,None]*b-ku
    return np.stack([p1,p2,c,d,g],axis=1),p4,j4,S*rho


@lru_cache(None)
def _coeff(D):
    den,mon,M=matrix(D)
    # zero-pad monomials by a unit. Contract over tensor columns first in BLAS.
    return np.array(den), np.array([list(t)+[7]*(3-len(t)) for t in mon]), M.reshape(-1,len(mon))


def p2(p5,S,x,y,u,D=4):
    """Raw P^2, exact x,y instead of nearly collinear four-vector products."""
    a,b,c,d,g=p5.transpose(1,0,2)
    K=c+d
    n=(c-d)/np.sqrt(u)[...,None]
    A,B,C=dot(a,K),dot(b,K),dot(g,K)
    X,Y=S*x,S*y
    prop=np.array([S,S,X,2*A+u,X+2*(A+C)+u,Y,2*B+u,Y+2*(B+C)+u])
    raw=np.array([S*(1-x-y)/2,X/2,Y/2,A,B,C,u*np.ones_like(S),np.ones_like(S)])
    den,mon,M=_coeff(D)
    pro=1/(prop[den[:,0]]*prop[den[:,1]]*prop[den[:,2]]*prop[den[:,3]])
    pol=M@(raw[mon[:,0]]*raw[mon[:,1]]*raw[mon[:,2]])
    H=np.einsum('ij,ikj->kj',pro,pol.reshape(len(den),8,-1))
    t=dot(n[:,None],p5[:,[0,1,4]]).T
    return 2/u*(H[0]-H[1]-sum(H[j+2]*t[r]*t[s] for j,(r,s) in enumerate(TAU)))


def observable(p):
    """Inclusive and C-parameter (weight 6 z (1-z) of the ordered EEC)."""
    q=np.zeros(len(p))
    for i in range(p.shape[1]):
        for j in range(i):
            a,b=p[:,i],p[:,j]
            h=dot(a,b)
            q+=h*(1-h/(2*a[:,0]*b[:,0]))
    return np.stack([np.ones(len(q)),6*q],axis=1)


def local(v,u,z=None,paired=False):
    """Integrands [RR-S, 3B/2] per du. No one-loop finite remainder here.
    z=None gives columns [inclusive,C], z supplied gives one SS column per dz.
    """
    p5,p4,j4,jrad=kin(v,u,z)
    rho,beta=v.T[4:6]
    x,y=rho*beta,rho*(1-beta)
    S=jrad/rho
    B=born(p4)
    weight=lambda p:observable(p) if z is None else np.ones((len(v),1))
    V=B[:,None]*weight(p4)
    A=antenna(x,y)
    def raw(p):
        return p2(p,S,x,y,u)[:,None]*weight(p)
    R=raw(p5)
    if paired:
        va=v.copy()
        va[:,6]=(va[:,6]+.5)%1.
        R=(R+raw(kin(va,u,z)[0]))/2
    return ((j4*rho/32)[:,None]*(S[:,None]*R-(2*A)[:,None]*V),
            (3*j4/32)[:,None]*V)


def hard(v,u,z=None):
    """Remaining primary one-loop finite insertion. Fails closed if unavailable."""
    from abrr_virt import remainder
    p4,j4,_=four(v,u,z)
    W=observable(p4) if z is None else np.ones((len(v),1))
    return (j4*remainder(p4)/16)[:,None]*W
