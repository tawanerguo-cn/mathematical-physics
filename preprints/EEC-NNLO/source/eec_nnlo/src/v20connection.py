"""Push a purely logarithmic connection along an affine positive ray.
Regularised endpoint constants are propagated separately from the connection.
"""
from v20jetr import *
from scipy.sparse import csr_matrix,coo_matrix,eye as speye,kron,vstack,hstack,block_diag
from flint import fmpq_mat
import numpy as np
import time
from math import prod
@lru_cache(None)
def factors_all(f):
    p=pp(f)
    return tuple((fkey(norm(g)),int(k))for g,k in p.factor()[1])
def facts(p):
    assert p
    return factors_all(fkey(p))
def identity(n):return speye(n,dtype=np.int64,format='csr')
def sparse(k):return csr_matrix((k,k),dtype=np.int64)
def expand(D,P,M,rate=1):
    for f,v in facts(P):
        D[f]=D[f]+M*(rate*v) if f in D else M*(rate*v)
def clean(D):
    for f in D:
        D[f].eliminate_zeros()
        A=D[f].astype(np.int64)
        assert (A!=D[f]).nnz==0
        D[f]=A
    return D
def delta0(U,V):
    a,b=U;c,d=V
    return b*c-a*d
def lift(M,i,j,s):
    if not M.nnz:return sparse(M.shape[0]*s)
    e=coo_matrix(([1],([i],[j])),shape=(s,s),dtype=np.int64)
    return kron(e,M,format='csr')

class Integrate:
    def __init__(self,D,j):
        self.D=D;self.j=j
        n=self.n=next(iter(D.values())).shape[0]
        t=ring().gens()[j]
        self.t=t
        self.x0=fkey(t)
        self.zero=D.get(self.x0,sparse(n))
        self.support=sorted(k for k in D if deg(k)[j] and k!=self.x0)
        for k in self.support:
            if deg(k)[j]>1:raise ValueError('nonlinear',j,pp(k))
        self.roots=[split(k,j)for k in self.support]
        self.M=[D[k]for k in self.support]
        self.total=sum(self.M,self.zero)
        self.s=len(self.M)
    def push(self):
        D,j,n,s=self.D,self.j,self.n,self.s
        R={}
        for key,M in D.items():
            if not deg(key)[j]:
                R[key]=kron(identity(s),M,format='csr')
        for i,(a,b) in enumerate(self.roots):
            expand(R,a,kron(identity(s),self.M[i],format='csr'))
            # p_i = b/a; the integral of the total derivative gives the 0 endpoint.
            H=lift(self.zero,i,i,s)
            for k,V in enumerate(self.M):
                H=H+lift(V,i,k,s)
            expand(R,b,H);expand(R,a,H,-1)
            for k in range(i):
                W=lift(self.M[k],i,i,s)-lift(self.M[k],i,k,s)
                W+=lift(self.M[i],k,k,s)-lift(self.M[i],k,i,s)
                expand(R,delta0((a,b),self.roots[k]),W)
                expand(R,a,W,-1);expand(R,self.roots[k][0],W,-1)
        return clean(R)

def initial(I,p,ext=()):
    U,F,T=make(I,p)
    g=ring().gens()
    H={}
    for a,e in [(U,-3),(F,2),(sum(g[:4]),-8),*zip(g[:4],(4,4,1,1))]:
        expand(H,a,identity(1),e)
    for a in ext:
        h=sum(g[j]for j in range(4) if a>>j&1)
        expand(H,h,sparse(1))
    for p0 in T.values():
        if not isinstance(p0,int):expand(H,p0,sparse(1))
    return clean(H)

def zero_modes(M):
    if M.shape[0]>300:return None
    return M.shape[0]-fmpq_mat(M.toarray().tolist()).rank()
def lead(f,order):
    return min((tuple(k[i] for i in order),int(c))for k,c in f.terms())
def flags(roots,order):
    L=defaultdict(list)
    for i,(a,b) in enumerate(roots):
        ra,ca=lead(a,order)
        rb,cb=lead(b,order)
        L[tuple(v-u for u,v in zip(ra,rb))].append((i,Q(cb,ca)))
    return [L[k]for k in sorted(L,reverse=True)]
def info(I,p,order,ext=(),show=False):
    D=initial(I,p,ext)
    print(I,p,order)
    for i,j in enumerate(order):
        L=Integrate(D,j)
        F=flags(L.roots,order[i+1:])
        if show:print([str(pp(z)) for z in L.support])
        print(j,L.n,L.s,zero_modes(L.zero),zero_modes(L.total),F,flush=True)
        D=L.push()
    return D
if __name__=='__main__':
    info((7,15),(0,3),[7,4,10,2,3,1],(5,))
    info((13,15),(0,3),[7,10,4,1,2,3],(5,))
