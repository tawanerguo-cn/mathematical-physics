"""Sparse, batched reduction on the t sphere. Same connection as v20jbeam3.

Partial fractions are taken *before* any matrix action.  Collisions of Y
monomials in the input then cost additions instead of full matrix products.
"""
from collections import Counter,defaultdict
from functools import lru_cache
from v20rfbeam_core import j3,jm,b,one,zero,clean,Q
import sympy as s

@lru_cache(None)
def partial(a,c,d):
    # All factors here are monic: t, t-1, t-Y.
    if c<0 and d<0:
        split=((a,c,d+1,1,0,-1),(a,c+1,d,-1,0,-1))
    elif a<0 and c<0:split=((a+1,c,d,1,0,0),(a,c+1,d,-1,0,0))
    elif a<0 and d<0:split=((a+1,c,d,1,-1,0),(a,c,d+1,-1,-1,0))
    elif c>0:split=((a+1,c-1,d,1,0,0),(a,c-1,d,-1,0,0))
    elif d>0:split=((a+1,c,d-1,1,0,0),(a,c,d-1,-1,1,0))
    elif a>0 and c<0:split=((a-1,c+1,d,1,0,0),(a-1,c,d,1,0,0))
    elif a>0 and d<0:split=((a-1,c,d+1,1,0,0),(a-1,c,d,1,1,0))
    else:return ((1 if c else 2 if d else 0,a+c+d,0,0,1),)
    out=Counter()
    for r,t,w,v,g,l in split:
        for i,n,x,y,m in partial(r,t,w):out[i,n,x+g,y+l]+=m*v
    return tuple((*k,v)for k,v in out.items()if v)

@lru_cache(None)
def kernels(moving):
    M=jm.moving()[:3] if moving else [*j3.tconn(),2*s.eye(4)]
    d=M[0].rows
    K=list(map(j3.smrow,M))
    H=K+[j3.smrow(sum(M,s.zeros(d)))]
    U=s.Matrix.hstack(*M[0].nullspace())
    Z=s.Matrix.hstack(*M[0].T.nullspace()).T
    proj=U*(Z*U).inv()*Z
    A=-M[1].row_join(M[2])
    residue=proj*A
    V=(M[0]+proj).inv()*(A-residue)
    @lru_cache(None)
    def kernel(i,n,k,der):
        if n==-1:
            if der:return tuple((a,Q(str(c)))for a,c in enumerate(residue[k,:])if c)if i==0 else ()
            if i:return ((d*(i-1)+k,1),)
            return tuple((a,Q(str(c)))for a,c in enumerate(V.row_join(U)[k,:])if c)
        inv=j3.maction(n+1,H[i if n<0 else 3],k)
        dev=j3.maction(n+1,H[i if n<0 else 3],k,True)if not der and(n>=0 or i==0)else {}
        L=defaultdict(zero)
        for j in range(3):
            if i==j:continue
            E=[0,0,0];E[i]=n+1;E[j]=-1
            val=j3.matmul(K[j],inv)
            extra=defaultdict(zero)
            if not der:
                j3.accumulate(extra,j3.matmul(K[j],dev))
                if not j:j3.accumulate(extra,inv)
            for m,p,x,y,w in partial(*E):
                if (m,p)==(i,n):continue
                assert abs(p+1)<abs(n+1)
                for row,mode in ((val,der),(extra,True)):
                    for l,v in row.items():L[m,p,x,y,l,mode]+=w*v
        return tuple((*u,v)for u,v in clean(L).items())
    return kernel

def project(W,moving,stats):
    rows=defaultdict(lambda:defaultdict(zero))
    for (r,x,y,u,(k,a,c,d)),w in W.items():
        if (c+d)%2:w=-w
        for i,n,p,q,g in partial(a,c,d):
            rows[i,n][r,x+p,y+q,u,k,False]+=w*g
    out=defaultdict(zero)
    kernel=kernels(moving)
    stats['t_partial']=sum(map(len,rows.values()))
    while rows:
        i,n=max(rows,key=lambda z:abs(z[1]+1))
        L=rows.pop((i,n))
        if n==-1:
            for (r,x,y,u,k,der),w in L.items():
                if not w:continue
                for j,v in kernel(i,n,k,der):out[0,16*j+r,(x,y,u)]+=v*w
            continue
        for (r,x,y,u,k,der),w in L.items():
            if not w:continue
            for m,p,a,c,l,mode,v in kernel(i,n,k,der):
                rows[m,p][r,x+a,y+c,u,l,mode]+=w*v
    return clean(out)

