"""Independent colour-ordered qqbar ggg currents at unit mass."""
import numpy as np
from singlet_born import matrices
from itertools import permutations,combinations,product
from functools import lru_cache
import ctypes as ct
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
orders=list(permutations((2,3,4)))
pairs=list(combinations(range(5),2))
eta=np.array([1,-1,-1,-1])
gam=matrices(4)
def dot(u,v):return (u*eta)@v
def slash(p):return np.einsum('a,aij->ij',eta*p,gam)
def sample(seed):
    rng=np.random.default_rng(seed)
    p=rng.normal(size=(5,4))
    p[4,1:]=-p[:4,1:].sum(axis=0)
    p[:,0]=np.linalg.norm(p[:,1:],axis=1)
    return p/p[:,0].sum()
def pol(p):
    n=p[1:]/p[0]
    u=np.cross(n,np.eye(3)[np.argmin(abs(n))])
    u/=np.linalg.norm(u)
    return [np.r_[0,u],np.r_[0,np.cross(n,u)]]
def currents(p,E,sg=-1,four=1,words=orders):
    q=p.sum(axis=0)
    @lru_cache(None)
    def K(a):return sum((p[i] for i in a),np.zeros(4))
    @lru_cache(None)
    def gl(a):
        if len(a)==1:return E[a[0]-2]
        v=np.zeros(4)
        for j in range(1,len(a)):
            b,c=a[:j],a[j:]
            X,Y=gl(b),gl(c)
            v+=sg*(dot(X,Y)*(K(b)-K(c))+2*dot(X,K(c))*Y-2*dot(Y,K(b))*X)
        if len(a)==3:
            X,Y,Z=[gl((i,)) for i in a]
            v+=four*(2*dot(X,Z)*Y-dot(X,Y)*Z-dot(Y,Z)*X)
        return v/dot(K(a),K(a))
    @lru_cache(None)
    def vertex(a):return slash(gl(a))
    @lru_cache(None)
    def prop(a):
        k=K(a)
        return slash(k)/dot(k,k)
    @lru_cache(None)
    def before(a):
        if not a:return np.eye(4)
        return sum(before(a[:j])@vertex(a[j:]) for j in range(len(a)))@prop((0,)+a)
    @lru_cache(None)
    def after(a):
        if not a:return np.eye(4)
        return -prop((1,)+a)@sum(vertex(a[:j])@after(a[j:]) for j in range(1,len(a)+1))
    return np.array([sum(before(a[:j])@gam@after(a[j:]) for j in range(len(a)+1)) for a in words])
def gram(p,sg=-1,four=1,ward=True,words=orders):
    a,b=slash(p[0]),slash(p[1])
    W=np.zeros((len(words),len(words)),dtype=complex)
    pols=[pol(t) for t in p[2:]]
    bad=0.
    for E in product(*pols):
        x=currents(p,E,sg,four,words)
        M=a@x@b
        adj=gam[0]@x.conj().swapaxes(-2,-1)@gam[0]
        W+=np.einsum('iaxy,jayx,a->ij',M,adj,-eta)
        if ward:
            norm=np.linalg.norm(M)
            bad=max(bad,np.linalg.norm(np.einsum('iaxy,a->ixy',M,eta*p.sum(axis=0)))/norm)
            for k in range(len(p)-2):
                F=list(E);F[k]=p[k+2]/p[k+2,0]
                bad=max(bad,np.linalg.norm(a@currents(p,F,sg,four,words)@b)/norm)
    return W.real,bad
@lru_cache(None)
def library():
    lib=ct.CDLL(str(ROOT/'build/nsref/rv.so'))
    funcs=[lib.a345_,lib.a345p_,lib.a345q_]
    for f in funcs:
        f.argtypes=[ct.POINTER(ct.c_double)]*10
        f.restype=ct.c_double
    return funcs
def source(p):
    rows=[]
    has_dll=(ROOT/'build/nsref/rv.so').exists()
    if not has_dll:
        from pure5_archive import kernels,evaluate
        K,_=kernels()
    for perm in orders:
        q=p[[0,1,*perm]]
        args=[ct.c_double(2*dot(q[i],q[j])) for i,j in pairs]
        rows.append([f(*args) for f in library()] if has_dll else evaluate(K,2*(q*eta)@q.T))
    return np.array(rows)
def antenna(W):
    rows=[]
    for i,(a,b,c) in enumerate(orders):
        x=[t for t,k in enumerate(orders) if k.index(a)<k.index(b)]
        rows.append([W[i,i],W[np.ix_(x,x)].sum(),W.sum()])
    return np.array(rows)
if __name__=='__main__':
    p=sample(11)
    ref=source(p)
    for sign,contact in product([-1,1],repeat=2):
        H,w=gram(p,sign,contact)
        print(sign,contact,w,antenna(H)/ref)
