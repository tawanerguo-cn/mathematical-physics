"""Global recoil of the two unmeasured quarks, keeping the measured pair fixed."""
import numpy as np
from mpmath import mp
try:
    from .singlet_eik import _boost,dot,soft,charge_interference,angle
except ImportError:
    from singlet_eik import _boost,dot,soft,charge_interference,angle

def Pframe(pt,measured):
    pt=np.asarray(pt,dtype=float)
    un=[i for i in range(4) if i not in measured]
    if len(un)!=2:raise ValueError('two distinct measured quark indices required')
    P=pt[un].sum(axis=0)
    M=np.sqrt(dot(P,P))
    l=np.linalg.norm(P[1:])
    n=P[1:]/l if l>0 else np.array([0.,0.,1.])
    return un,M,n,P[0]/M,l/M

def recoil(pt,measured,x,n):
    un,M,b,c,s=Pframe(pt,measured)
    n=np.asarray(n,dtype=float)
    if not 0<x<1 or abs(np.linalg.norm(n)-1)>1e-12:raise ValueError('invalid soft variables')
    p5=np.vstack([pt,np.zeros(4)])
    a=_boost(pt[un],c,-s,b)
    lam=np.sqrt(1-x)
    a=lam*_boost(a,(1-x/2)/lam,-x/(2*lam),n)
    p5[un]=_boost(a,c,s,b)
    p5[-1]=_boost(M*x*np.r_[1,n]/2,c,s,b)
    return p5

def pairs_P(pt,measured):
    un,M,b,c,s=Pframe(pt,measured)
    # Use the mass and scalar products to avoid changing the energy convention.
    P=pt[un].sum(axis=0)
    E=dot(P,pt)/M
    from itertools import product
    return M*M,[(2*dot(pt[i],pt[j]),dot(pt[i],pt[j])/(2*E[i]*E[j]),(-1)**(i+j)) for i,j in product((0,1),(2,3))]

def exact(P2,pairs,eps,L=0):
    e=mp.mpf(eps)
    return (-4*mp.exp(e*(L-mp.log(P2)))*mp.beta(-2*e,1-e)
            *mp.fsum(sig*angle(z,e) for s,z,sig in pairs))

def expansion(P2,pairs,L=0):
    ell=mp.fsum(sig*mp.log(z) for s,z,sig in pairs)
    f=mp.fsum(sig*(mp.log(z)**2+2*mp.polylog(2,1-mp.mpf(z))) for s,z,sig in pairs)
    return 2*ell,2*(L-mp.log(P2))*ell-f

def local_density(pt,measured,x,n):
    try:
        from .singlet_eik_tree import Gs,real
    except ImportError:
        from singlet_eik_tree import Gs,real
    p5=recoil(pt,measured,x,n)
    P2=pairs_P(pt,measured)[0]
    return P2*x/2*(real(p5)-soft(np.vstack([pt,p5[-1]]))*Gs(pt))
