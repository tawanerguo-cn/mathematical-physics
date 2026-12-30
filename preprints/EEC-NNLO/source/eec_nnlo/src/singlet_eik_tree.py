"""Four-dimensional vector singlet tree currents with the symmetric three-generator trace.
Inputs 1=q, 2=qbar, 3=Q, 4=Qbar, 5=g in q rest frame, all labeled, no color/couplings.
Only for the charge-symmetric EEC with each quark line reversal averaged.
"""
from itertools import permutations
import numpy as np
try:
    from .singlet_eik import UNIT,ETA,dot,mapped,soft
except ImportError:
    from singlet_eik import UNIT,ETA,dot,mapped,soft

def _gamma():
    z=np.zeros((2,2),complex)
    sigma=[np.array(s) for s in ([[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]])]
    return np.array([np.diag([1,1,-1,-1])]+[np.block([[z,s],[-s,z]]) for s in sigma])
GAMMA=_gamma()
G=[GAMMA[:,None,None],GAMMA[None,:,None],GAMMA[None,None,:]]

def slash(p): return np.einsum('m,mij->ij',p*ETA,GAMMA)

def spinors(p):
    # sum u u^dagger = (gamma.p) gamma0 = sum v v^dagger for massless fermions
    w,v=np.linalg.eigh(slash(p)@GAMMA[0])
    if min(w[2:])<=0: raise ValueError('positive null momenta required')
    return v[:,2:]*np.sqrt(w[2:])

def _chain(legs,i,vertices):
    p,u=legs
    left=u[i].conj().T@GAMMA[0]
    right=u[i+1]
    acc=0
    for order in permutations(vertices):
        q=p[i].copy()
        m=left
        for j,(axis,k) in enumerate(order):
            m=m@G[axis]
            if j+1<len(order):
                # Stable representation of the two outer propagators if the gluon is soft.
                q=q+k
                if j+2==len(order) and order[-1][0]==2:
                    q=-p[i+1]-order[-1][1]
                den=dot(q,q)
                if j==0 and axis==2: den=2*dot(p[i],k)
                if j+2==len(order) and order[-1][0]==2:
                    den=2*dot(p[i+1],order[-1][1])
                m=m@(slash(q)/den)
        acc=acc+m@right
    return acc

def _current(legs,photon,emitter=None):
    """photon and emitter specify line by zero-based quark label 0 or 2."""
    p,u=legs
    other=2-photon
    link=p[other]+p[other+1]
    if emitter==other: link=link+p[4]
    vertices={photon:[(0,-UNIT),(1,link)],other:[(1,-link)]}
    if emitter is not None:
        vertices[emitter].append((2,p[4]))
    c1=_chain(legs,0,vertices[0])
    c2=_chain(legs,2,vertices[2])
    return np.einsum('mbrij,mbrkl,b->mrijkl',c1,c2,ETA)/dot(link,link)

def currents(p):
    p=np.asarray(p,dtype=float)
    legs=p,[spinors(x) for x in p[:4]]
    emit=[None] if len(p)==4 else [0,2]
    return {(ph,e):_current(legs,ph,e) for ph in (0,2) for e in emit}

def spin_sum(c,d,have_gluon):
    return np.einsum('mrijkl,mrijkl,m,r->',c,d.conj(),-ETA,-ETA if have_gluon else np.ones(1)).real/8

def Gs(p4):
    j=currents(p4)
    return spin_sum(j[0,None],j[2,None],False)

def five(j):
    return spin_sum(j[0,0],j[2,2],True)+spin_sum(j[0,2],j[2,0],True)

def real(p5):
    """Five-body kinematic interference, multiplies kappa/32 * 8pi^2 [dk] lambda^4 dPhi4(reduced) in project units."""
    return five(currents(p5))

def weight(p,fun):
    """Test function on ordered-pair EEC restricted to distinct particles."""
    return sum(2*v[0]*w[0]*fun(dot(v,w)/(2*v[0]*w[0])) for i,v in enumerate(p) for w in p[i+1:])

def subtracted(p5,fun):
    """Local RR counterevent, for a smooth open-angle test function. Excludes phase space."""
    pt=mapped(p5)
    return real(p5)*weight(p5,fun)-soft(p5)*Gs(pt)*weight(pt,fun)
