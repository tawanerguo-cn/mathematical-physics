"""Vector singlet q qbar Q Qbar interference with one unresolved gluon.
All invariants dimensionless in q rest frame, Q=1. RR/RV kernels multiply kappa Gs/32.
"""
from mpmath import mp
import numpy as np
ETA=np.array([1.,-1.,-1.,-1.])
UNIT=np.array([1.,0.,0.,0.])
DIPOLES=((0,2,1),(0,3,-1),(1,2,-1),(1,3,1))

def dot(p,k):
    return np.sum(p*k*ETA,axis=-1)

def _boost(p,c,s,n):
    e=p[...,0]
    v=p[...,1:]
    u=v@n
    return np.concatenate([(c*e+s*u)[...,None],v+n*((c-1)*u+s*e)[...,None]],axis=-1)

def recoiled(pt,x,n):
    """Inverse global soft map. Returns p1..p4,k with sum q."""
    pt=np.asarray(pt,dtype=float)
    n=np.asarray(n,dtype=float)
    if not 0<x<1 or abs(np.linalg.norm(n)-1)>1e-12: raise ValueError('0<x<1, n unit required')
    if pt.shape!=(4,4) or not np.allclose(pt.sum(axis=0),UNIT):raise ValueError('four-body q-rest momenta required')
    lam=np.sqrt(1-x)
    k=x*np.r_[1.,n]/2
    p=lam*_boost(pt,(1-x/2)/lam,-x/(2*lam),n)
    return np.vstack([p,k])

def mapped(p5):
    """Global soft map 5 -> 4, dropping final gluon."""
    p5=np.asarray(p5,dtype=float)
    k=p5[-1]
    x=2*k[0]
    if not 0<x<1:raise ValueError('require 0<x_k<1')
    n=k[1:]/k[0]
    lam=np.sqrt(1-x)
    return _boost(p5[:-1],(1-x/2)/lam,x/(2*lam),n)/lam

def soft(p5):
    """Physical-leg eikonal coefficient, including the two sides of the cut."""
    p5=np.asarray(p5)
    k=p5[-1]
    inv=dot(p5[:4],k)
    return -2*sum(sig*dot(p5[i],p5[j])/(inv[i]*inv[j]) for i,j,sig in DIPOLES)

def charge_interference(pt):
    """Four (s,z,sign) tuples. Evaluate with common precision from float input."""
    pts=[[mp.mpf(float(a)) for a in v] for v in pt]
    def pair(i,j,sig):
        x,y=pts[i],pts[j]
        s=2*(x[0]*y[0]-mp.fdot(x[1:],y[1:]))
        z=s/(4*x[0]*y[0])
        if not (s>0 and 0<z<=1+mp.mpf('1e-14')): raise ValueError('nondegenerate, future null legs required')
        return s,min(z,mp.one),sig
    return [pair(i,j,sig) for i,j,sig in DIPOLES]

def angle(z,eps):
    """Integrated dipole including (4*pi)^eps exp(gamma*eps)/(4*pi)."""
    e=mp.mpf(eps)
    z=mp.mpf(z)
    return (-mp.exp(mp.euler*e)*mp.gamma(1-e)/mp.gamma(1-2*e)
            * z**(-e)*mp.hyp2f1(-e,-e,1-e,1-z)/e)

def exact_insertions(pairs,eps,scale_log=0):
    """Analytic continuation of RR and Catani I^(1)+conjugate. No finite RV remainder."""
    e=mp.mpf(eps)
    scale=mp.exp(e*scale_log)
    rr=-4*mp.beta(-2*e,4-3*e)*mp.fsum(sign*angle(z,e) for s,z,sign in pairs)
    cat=2*mp.exp(mp.euler*e)/mp.gamma(1-e)*mp.cos(mp.pi*e)*(1/e**2+3/(2*e))
    rv=cat*mp.fsum(sign*s**(-e) for s,z,sign in pairs)
    return rr*scale,rv*scale

def finite_insertions(pairs,scale_log=0):
    """Excludes common d-dimensional four-body density. Returns pole, finite separately."""
    ell=mp.fsum(sign*mp.log(s) for s,z,sign in pairs)
    rr=(mp.mpf(22)/3+2*scale_log)*ell-mp.fsum(
        sign*(mp.log(z)**2+2*mp.polylog(2,1-z)) for s,z,sign in pairs)
    rv=-(3+2*scale_log)*ell+mp.fsum(sign*mp.log(s)**2 for s,z,sign in pairs)
    return {'rr_pole':2*ell,'rv_pole':-2*ell,'rr_finite':rr,'rv_finite':rv,'sum':rr+rv}

def example():
    """Asymmetric four-body point, exact momentum conservation up to rounding."""
    vec=np.asarray([[1.,2.,2.],[-3.,1.,.5],[.5,-2.,1.25]])
    vec=np.vstack([vec,-vec.sum(axis=0)])
    p=np.column_stack([np.linalg.norm(vec,axis=1),vec])
    return p/sum(p[:,0])
