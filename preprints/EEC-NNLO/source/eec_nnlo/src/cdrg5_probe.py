"""Direct gamma matrices, including non-transverse states before the ghost cut."""
from cdrg5_core import *
import pure5_bg as bg
import numpy as np
from itertools import permutations
from singlet_born import matrices
def amplitude(p, diagrams,loose,groups=1,J=None):
    D=p.shape[1];gamma=matrices(D);eta=np.array([1]+[-1]*(D-1));size=gamma.shape[-1]
    # Arguments contracted with unit four-vectors including the metric.
    @lru_cache(None)
    def vec(x):return np.array(x)@p
    @lru_cache(None)
    def prop(m):
        v=np.array([int(bool(m&(1<<i))) for i in range(5)])@p
        b=(v*eta)@v
        return 1/b if J is None else sum((1-b)**r for r in range(J))
    @lru_cache(None)
    def sl(x):
        if type(x)==int:
            r=(-x-1 if -x<=loose else 1)
            shape=[1]*loose;shape[r]=D
            return (gamma*eta[:,None,None]).reshape(*shape,size,size)
        return np.einsum('i,ijk->jk',vec(x)*eta,gamma)
    @lru_cache(None)
    def ip(x,y):
        if type(x)!=int and type(y)!=int:return (vec(x)*eta)@vec(y)
        if type(x)!=int:return ip(y,x)
        r=(-x-1 if -x<=loose else 1);shape=[1]*loose;shape[r]=D
        if type(y)==int:
            shape[(-y-1 if -y<=loose else 1)]=D
            return np.diag(eta).reshape(*shape,1,1)
        return (vec(y)*eta).reshape(*shape,1,1)
    out=np.zeros((groups,6)+(D,)*loose+(size,size),complex)
    for family,i,(c,w,f,d) in diagrams:
        V=prod(prop(m) for m in d)*prod(ip(x,y) for x,y in f)*c
        X=sl(w[0])
        for a in w[1:]:X=X@sl(a)
        out[family,i]+=V*X
    return out.reshape(groups,6,-1,size,size)
def matrix(p,X,Y,weights=None):
    D=p.shape[1];gamma=matrices(D);eta=np.array([1]+[-1]*(D-1))
    a,b=np.einsum('bi,ijk->bjk',p[:2]*eta,gamma)
    if weights is None:
        n=2 if X.shape[2]==D**2 else 4
        weights=np.array([prod(v) for v in product(eta,repeat=n)])
    adj=gamma[0]@Y.conj().swapaxes(-2,-1)@gamma[0]
    return np.einsum('hiaxy,ljayx,a->hlij',a@X@b,adj,weights,optimize=True).real*(4/gamma.shape[-1])
def transverse(p):
    D=p.shape[1]
    X=amplitude(p,[(0,i,d) for i,a in enumerate(orders) for d in tree(a)],4)
    n=X.shape[-1];X=X.reshape(6,D,D,D,D,n,n)
    def physical(v):
        # General spatial null-vector complement, including extra dimensions.
        u=v[1:]/v[0]
        Q,_=np.linalg.qr(u[:,None],mode='complete')
        return np.pad(Q[:,1:].T,((0,0),(1,0)))
    eps=list(map(physical,p[2:]))
    T=np.einsum('imrstxy,ar,bs,ct->imabcxy',X,*eps,optimize=True).reshape(1,6,-1,n,n)
    weights=np.repeat([-1]+[1]*(D-1),(D-2)**3)
    return projection(matrix(p,T,T,weights))[0,0]
def projection(G):
    m=np.array([[color(i,j) for j in range(6)] for i in range(6)])
    return np.einsum('...ij,ijc->...c',G,m)/(4*192)
def batch(p,J=None):
    raw=amplitude(p,[(0,i,d) for i,a in enumerate(orders) for d in tree(a)],4,J=J)
    full=projection(matrix(p,raw,raw))[0,0]
    gh=0
    for a,b,k in orders:
        x=amplitude(p,ghost(a,b,k),2,4,J)
        y=amplitude(p,ghost(b,a,k),2,4,J)
        gh+=projection(matrix(p,x,y))
    return full,gh
def scan(p):
    physical=projection(bg.gram(p,ward=False)[0])
    full,gh=batch(p)
    print('phys,raw,res',physical,full,physical-full)
    sols=[]
    for h in product((-1,1),repeat=3):
        vec=[1,*h]
        g=np.einsum('i,j,ijc->c',vec,vec,gh)
        print(h,'ratio',(physical-full)[1:]/g[1:])
if __name__=='__main__':
    scan(bg.sample(20))
    scan(bg.sample(11))
