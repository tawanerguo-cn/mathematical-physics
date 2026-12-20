"""Homogeneous pole projection on true normal cones of a Mellin integral."""
from flint import fmpq as Q, fmpq_mat, fmpz_mat
from collections import Counter
from functools import lru_cache
from itertools import combinations
from random import Random
import numpy as np

def independent(V,d):
    a=fmpz_mat(V.T.tolist())
    red,den,rank=a.rref()
    if rank!=d:raise ValueError((rank,d))
    return [next(i for i in range(V.shape[0])if red[k,i])for k in range(d)]
@lru_cache(None)
def slice_matrix(n,axis,d=5,seed=101):
    rng=Random(seed+1234567*n)
    A=[[int(i==axis)]+[rng.randint(-1009,1009)for j in range(d-1)]for i in range(n)]
    return fmpq_mat(A)
def projection(Vface,Sface,axis,d=5,seed=101):
    V=np.asarray(Vface,dtype=np.int64)
    S=np.asarray(Sface,dtype=np.int64)
    m,n=V.shape
    M=fmpq_mat(V.tolist());T=fmpq_mat(S.reshape(-1,1).tolist())
    ids=independent(V,d)
    A=fmpq_mat(V[ids].tolist())
    U=fmpq_mat(S[ids].reshape(-1,1).tolist())
    R=slice_matrix(n,axis,d,seed)
    g=R*(A*R).solve(-U)
    assert M*g+T==fmpq_mat(m,1)
    return [g[i,0]for i in range(n)]
def weight(V,S,rays,cols,pull,axis,d=5):
    """S is the b coefficient in v20degrees_mellin (one angular shift removed).
    The complementary coordinates are left untransformed in the residue.
    """
    V=np.asarray(V,dtype=np.int64)
    S=np.asarray(S,dtype=np.int64)
    n=V.shape[1];p=[i for i in range(n)if i not in cols]
    assert len(p)==d
    W=Counter()
    for part in pull._generate(sum(1<<int(i)for i in rays),d):
        B=V[list(part)]
        k=abs(int(fmpz_mat(B[:,p].tolist()).det()))
        assert k
        j=tuple(sorted((int(V[i,axis]),int(S[i]))for i in part))
        W[j]+=k
    return W
@lru_cache(None)
def expand_one(key,j):
    """[h^j] product 1/(h*s-w)."""
    q=j+sum(not w for w,s in key)
    if q<0:return Q(0)
    a=[Q(1)]+[Q(0)]*q
    for w,s in key:
        if not w:a=[x/s for x in a]
        else:
            a[0]/=-w
            for i in range(1,q+1):a[i]=(s*a[i-1]-a[i])/w
    return a[-1]
def coeff(W,j=0):
    return sum((k*expand_one(key,j)for key,k in W.items()),Q(0))
def partial_one(key):
    """Returns c_(m,j) for product 1/(s*b-w*delta) =
    sum c_(m,j) b^(j-len(key)) (delta+m*b)^(-j), m=s/(-w)."""
    poles=Counter(Q(s,-w)for w,s in key if w)
    ans={}
    for m,t in poles.items():
        p=[Q(1)]+[Q(0)]*(t-1)
        for w,s in key:
            x=s+w*m
            if not x:
                p=[a/(-w)for a in p]
                continue
            p[0]/=x
            for i in range(1,t):p[i]=(p[i]+w*p[i-1])/x
        ans.update({(m,t-i):a for i,a in enumerate(p)if a})
    return ans
def partial(W):
    terms=Counter()
    for key,q in W.items():
        for k,v in partial_one(key).items():terms[k]+=q*v
    return {k:v for k,v in terms.items()if v}
