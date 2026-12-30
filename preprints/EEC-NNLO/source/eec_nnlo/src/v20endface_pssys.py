"""Three successive epsilon-form systems for primary qQ and gQ detectors."""
from functools import lru_cache
from collections import defaultdict
import sympy as s
from flint import fmpq as Q, fmpq_mat as Mat, fmpq_series as S,ctx
from v20endface_phi import shift_gauss
from v20end_barnes import e

# Positive-power labels d,1-d,1+d,n,1-n,B,C, j, j-p, j-q.
# B=1-n+nd, C=n+(1-n)d.  In pole coordinates
# d, d-1, d+1, n, n-1, n-1/(1-d), n+d/(1-d), j, j-p, j-q.
def norm(z):
    a,b,c,x,y,l,r,*j=z
    return (-1)**((b+y+r)%2),(a,b+l+r,c,x,y,l,r,*j)
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def mul(c,a):return tuple(c*x for x in a)
def unit(i,m):return tuple(int(i==j) for j in range(m))
def times(a,b):return tuple((v*w,add(i,j))for v,i in a for w,j in b)

def factor(g):
    return (-1,2,0,1,1,-1,0) if g else (1,0,0,1,-1,-1,0)
def diff(g,level,i,j):
    """Coefficient and powers of root i minus root j. j=3 on level 0 means 1."""
    if i>j:
        c,k=diff(g,level,j,i)
        return -c,k
    if level==2:return (0,1,-1)[i]-(0,1,-1)[j],()
    if level==1:
        return {(0,1):(-1,(0,0,0)),(0,2):(1,(0,-1,0)),(0,3):(-1,(1,-1,0)),
                (1,2):(1,(1,-1,0)),(1,3):(-1,(0,-1,0)),(2,3):(-1,(0,-1,1))}[i,j]
    # Physical roots p and q are both negative. p<q.
    if g:
        xp=(1,-2,0,-1,-1,0,0)
        xq=(1,-1,0,0,-1,0,0)
        x1p=(0,-2,0,-1,-1,1,1)
        x1q=(0,-1,0,0,-1,1,0)
    else:
        xp=(-1,0,0,-1,1,0,0)
        xq=(-1,1,0,0,1,0,0)
        x1p=(-1,0,0,-1,0,1,0)
        x1q=(-1,0,0,0,0,1,0)
    val={(0,1):xp,(0,2):xq,(0,3):(0,)*7,(1,2):add(xp,unit(5,7)),(1,3):x1p,(2,3):x1q}[i,j]
    c,z=norm(val)
    return (c if i==0 and j!=3 else -c),z

def push(g,L,K,level):
    upper=level==0
    d=L[0].rows
    m=len(L)+int(upper)
    out=[s.diag(*([p]*m)) for p in K]
    for i,row in enumerate(L):
        I=slice(i*d,(i+1)*d)
        for j,other in enumerate(L):
            if j==i:continue
            J=slice(j*d,(j+1)*d)
            for k,e0 in enumerate(diff(g,level,i,j)[1]):
                if e0:
                    out[k][I,I]+=other*e0
                    out[k][I,J]-=other*e0
        if upper:
            for k,e0 in enumerate(diff(g,level,i,3)[1]):
                if e0:
                    out[k][I,-d:]+=s.eye(d)*e0
                    out[k][-d:,-d:]+=row*e0
    return tuple(out)

@lru_cache(None)
def systems(g):
    a=s.Matrix([[0,1],[0,5]])
    b=s.Matrix([[3,-1],[3,-1]])
    K=(-s.eye(2),b,a)
    H=[k*(a+b)+h*s.eye(2)for k,h in zip(norm(factor(g))[1],(1,-6,0,-5,-1,0,0))]
    T=push(g,K,H,0)
    # The fourth n root has a zero matrix for q measurement.
    U=T[3:]
    V=push(g,U,T[:3],1)
    # Final tensor product with the energy Gauss system at 1-d.
    A=(s.Matrix([[0,0],[12,-2]]),s.Matrix([[0,1],[0,6]]),s.zeros(2))
    W=tuple(s.kronecker_product(p,s.eye(2))+s.kronecker_product(s.eye(p.rows),q)
            for p,q in zip(V,A))
    return K,U,W

@lru_cache(None)
def decomp(g,level,p):
    neg=[i for i,n in enumerate(p) if n<0]
    pos=[i for i,n in enumerate(p) if n>0]
    if len(neg)+len(pos)<=1 and (not pos or pos[0]==0):
        i=neg[0] if neg else 0
        return {(i,p[i],(0,)*(7,3,0)[level]):Q(1)}
    out=defaultdict(Q)
    def put(k,c,r):
        for (j,v,z),f in decomp(g,level,tuple(k)).items():out[j,v,add(r,z)]+=c*f
    if len(neg)>1:
        i,j=neg[:2]
        c,r=diff(g,level,i,j)
        k=list(p);k[j]+=1
        put(k,Q(1,c),mul(-1,r))
        k[j]-=1;k[i]+=1
        put(k,Q(-1,c),mul(-1,r))
    else:
        i=neg[0] if neg else 0
        j=next(a for a in pos if a!=i)
        c,r=diff(g,level,i,j)
        k=list(p);k[j]-=1
        put(k,c,r)
        k[i]+=1
        put(k,1,mul(0,r))
    return {k:v for k,v in out.items() if v}

@lru_cache(None)
def response(a,b,c):
    # F(a-3e,b-e;c-5e;1-1/L), before L^(3e) and integer factors.
    return shift_gauss(-3*e,-e,1-5*e,a,b,c-1,{(0,0,0,0):1},{(1,0,0,1):1})

@lru_cache(None)
def energy(a,b,c):
    # F(a+2e,b-6e;c-6e;1-d). Raise c first, avoiding a spurious contiguous resonance.
    U,V={(0,0,0,0):1},{(1,0,0,1):1}
    assert c>=1
    if c!=1:U,V=shift_gauss(2*e,-6*e,1-6*e,0,0,c-1,U,V,True)
    return shift_gauss(2*e,-6*e,c-6*e,a,b,0,U,V)
