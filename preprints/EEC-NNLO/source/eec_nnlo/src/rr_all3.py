"""All O(a^3) massless vector five-body trees in one convention.
The returned kernels are UNSUBTRACTED, not a four-dimensional integral for C.
Q=(1,0,0,0), dPi5=(16*pi**2)^3 dPhi5/Phi2, symmetry factors included.
The angular measurement is separate and must be permutation invariant.
"""
from itertools import permutations, combinations
from functools import lru_cache
from pathlib import Path
import numpy as np
import pure5_bg as g
import idt5 as t
import abrr_tree as b
from singlet_eik_tree import real
ROOT=Path(__file__).resolve().parents[1]
NAMES=('FFF','FFA','FAA','FFf','FAf','Fff','S')
ORD=tuple(a+(4,) for a in permutations(range(4)))
def weights(n,charges):
    e=np.array(charges,dtype=float)
    if n<2 or int(n)!=n or e.ndim!=1 or not np.isfinite(e).all() or not e@e>0:
        raise ValueError('need Nc>=2 and a nonzero real charge vector')
    cf=(n*n-1)/(2*n); f=len(e)/2
    return np.array([cf**3,cf**2*n,cf*n*n,cf**2*f,cf*n*f,cf*f*f,
                     e.sum()**2/(e@e)*(n*n-1)*(n*n-4)/n**2])
def check(p):
    p=np.asarray(p,dtype=float)
    if (p.shape!=(5,4) or not np.isfinite(p).all() or np.any(p[:,0]<=0)
        or np.max(abs(p.sum(axis=0)-[1.,0,0,0]))>2.e-11
        or np.max(abs(b.dot(p,p)))>2.e-11 or min(b.inv(p))<=0):
        raise ValueError('require resolved, positive, massless particles at Q=(1,0,0,0)')
    return p
def gluons(p):
    G,_=g.gram(p,ward=False)
    D,P,Q=g.antenna(G).sum(axis=0)/8
    Q/=6
    return np.array([Q/24,(P-3*Q)/48,(D-P+2*Q)/96])
def fourq(p):
    a=b.sums(p)
    return np.r_[t.rr(p),a['CF2f']/32,a['CFCAf']/32,0.,real(p)/64]
def kernel(p,average=True):
    p=check(p)
    u=gluons(p)
    v=np.mean([fourq(p[list(o)]) for o in ORD],axis=0) if average else fourq(p)
    return dict(qqggg=np.r_[u,np.zeros(4)],qqqqg=v,total=v+np.r_[u,np.zeros(4)])
def measurement(p):
    p=check(p)
    return [(i+1,j+1,b.dot(a,c)/(2*a[0]*c[0]),2*a[0]*c[0]) for (i,a),(j,c) in combinations(enumerate(p),2)]
if __name__=='__main__':
    p=b.event(np.random.default_rng(13221))
    v=kernel(p)
    print('UNSUBTRACTED tree, ordered EEC weight separate',NAMES)
    for name,a in v.items():print(name,a,a@weights(3,[2,-1,-1,2,-1]))
    print(measurement(p))
