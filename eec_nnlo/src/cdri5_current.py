"""Independent integer-dimensional current for validation only.
Complex irreducible Clifford matrices; all polarization indices are summed.
No split into extra-index orbits, dimensional fit or trace recurrence is used.
"""
import numpy as np
from idt5 import X, ORIENT
from functools import lru_cache,reduce
from itertools import product

@lru_cache(None)
def gammas(d):
    eye=np.eye(2,dtype=complex)
    x=np.array([[0,1],[1,0]],complex)
    y=np.array([[0,-1j],[1j,0]])
    z=np.diag([1.,-1.])
    m=d//2
    g=[]
    for i in range(m):
        for t in (x,y):g.append(reduce(np.kron,[z]*i+[t]+[eye]*(m-i-1)))
    if d%2:g.append(reduce(np.kron,[z]*m))
    g=np.array(g)
    g[1:]*=1j
    eta=np.r_[1.,-np.ones(d-1)]
    for i,j in product(range(d),repeat=2):
        assert np.array_equal(g[i]@g[j]+g[j]@g[i],2*eta[i]*(i==j)*np.eye(g.shape[-1]))
    return g,eta

def normalize(p,d):
    if len(p[0])>d:raise ValueError('Too many momentum components')
    m=np.zeros((5,d))
    m[:,:len(p[0])]=p
    t=m.sum(axis=0)
    return m/np.sqrt(t[0]**2-t[1:]@t[1:])

def invariants(p):
    from itertools import combinations
    return np.array([2*(a[0]*b[0]-a[1:]@b[1:]) for a,b in combinations(p,2)])

def ordered(p,d,J=1):
    g,eta=gammas(d)
    p=normalize(p,d)
    dim=g.shape[1]
    def dagger(v):return g[0]@v.swapaxes(-1,-2).conj()@g[0]
    def slash(a):return np.einsum('i,ijk->jk',a*eta,g)
    def inverse(a):
        s=a@(a*eta)
        if J is None:return 1/s
        return sum((1-s)**k for k in range(J))
    def prop(a):return slash(a)*inverse(a)
    p1,p2,p3,p4=map(slash,p[:4])
    def line(parts):
        a,b,c,e,k=parts
        K=c+e;L=K+k
        s,t=inverse(K),inverse(L)
        q,r=prop(a+L),prop(-b-L)
        leftk,rightk=prop(a+k),prop(-b-k)
        leftK,rightK=prop(a+K),prop(-b-K)
        l3,l4=prop(c+k),prop(-e-k)
        def fn(mu,nu):
            H,V=g[mu],g[nu]
            def current(U):return U@q@H+H@r@U
            z=current(g)
            PL=V@leftk@g@q@H+V@leftk@H@rightK@g+H@r@V@rightK@g
            PR=g@leftK@V@q@H+g@leftK@H@rightk@V+H@r@g@rightk@V
            SL=V@l3@g
            SR=g@l4@V
            # Contract the internal gluon with eta; external signs enter below.
            def contracted(u):return u*eta[:,None,None]
            P=(s*contracted(PL+PR),g)
            S=(t*contracted(z),SL+SR)
            W1=s*contracted(.5*(PL-PR)+t*(-L-K)[nu]*z)
            W=(np.concatenate([W1,.5*t*contracted(z),s*t*current(slash(K-k))[None,:,:],s*t*current(V)[None,:,:]]),
               np.concatenate([g,SR-SL,V[None,:,:],slash(k+L)[None,:,:]]))
            return P,S,W
        return fn
    first=line(p);second=line(p[list(X)])
    # Tr(p1 A p2 Dbar p3 B p4 Cbar). Work directly with real and virtual
    # gluon indices, keeping the equality of their physical label spaces.
    gram=np.zeros((3,3),complex)
    for mu,nu in product(range(d),repeat=2):
        left=[(p1@a@p2,p3@b@p4) for a,b in first(mu,nu)]
        right=[(dagger(c),dagger(r)) for c,r in second(mu,nu)]
        for i,j in ((0,0),(0,1),(1,0),(1,1),(0,2),(1,2),(2,0),(2,1)):
            a,b=left[i];c,r=right[j]
            m=a[:,None]@r[None,:];n=b[:,None]@c[None,:]
            gram[i,j]+=eta[mu]*eta[nu]*np.einsum('abij,abji->',m,n)
    gram*=4/dim/8
    assert np.max(np.abs(gram.imag))<1.e-10*max(1,np.max(np.abs(gram.real)))
    h=gram.real
    return np.array([h[:2,:2].sum(),h[0,2]-h[1,2]+h[2,0]-h[2,1]])

def full(p,d,J=1):
    k,l=sum(ordered(p[list(o)],d,J) for o in ORIENT)/4
    return np.array([-k/2,(2*k-l)/4,(l-k)/8])
if __name__=='__main__':
    import time
    from idt5_cdr import rank5
    from idt5 import event
    p=rank5(9871)
    a=event(np.random.default_rng(31))
    t=time.time()
    for d in range(4,10):
        u=full(a if d==4 else p,d)
        print(d,u,time.time()-t,flush=True)
