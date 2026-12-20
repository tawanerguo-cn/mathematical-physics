"""Generate a selected angular order after Q=1, without expanding all six distances.
The output has the same normalized rational period basis as v20rfsquare.Reduce.
"""
from collections import defaultdict
from math import comb
from functools import lru_cache
from flint import fmpq as Q,fmpq_poly as P
from v20rfsquare import geometry,tensor,base_rows,ISET,Reduce
one=P([1])

def choose(p,n):
    q=one
    for j in range(n):q=q*(p-j)/(j+1)
    return q

@lru_cache(None)
def insertions(N,j,kind,m,extra):
    """Return coefficient polynomials indexed by shifts.
    (dAlpha,dBeta,dA,dt,dk0,dk1,dp,dq,dy2,dz0,dz1).
    extra is the multiplicity increase of the outside denominator S_J.
    """
    L=N+j-3
    if extra<0 or extra>L or (extra and not m):return {}
    a=P([N+1,3]);c=P([-N-5,-8])
    G=choose(P([-m]),extra)
    A=[choose(a,i)for i in range(L+1)]
    C=[choose(c,i)*G for i in range(L+1)]
    out=defaultdict(P)
    for i in range(L-extra+1):
        for l in range(L-extra-i+1):
            k=L-extra-i-l
            W=A[i]*A[l]*C[k]
            for n in range(k+1):
                g=W*((-1)**n*comb(k,n))
                if kind==13:
                    for u in range(i+1):
                        # (V0/U0)^(l+k+extra) (z0/U0)^u = v^(l+k+extra) u_0^(-l-k-extra-u).
                        p=L-i
                        out[u+p+n,i-u,u+extra,n,0,0,p,-p-u,0,0,0]+=g*comb(i,u)
                else:
                    for u in range(i+1):
                        for v in range(l+1):
                            out[L-u-v+n,u+v,-u-v-k,n,u,v,L-i,L-l,-L,i-u,l-v]+=g*(comb(i,u)*comb(l,v))
    return {t:a for t,a in out.items()if a}

def raw(R,N,I,J,rows,col):
    kind=I[0]
    p=defaultdict(P)
    for j,i,m,T in rows:
        if i!=I:continue
        H=insertions(N,j,kind,len(m),len(J)-len(m))
        if not H:continue
        W=defaultdict(P)
        for c,b,X,D,n,d in T:
            if c==col:W[tuple(X),tuple(D)]+=P([0]*b+[Q(n,d)])
        for (X,D),f in W.items():
            tag,y,M,k=geometry(i,m,X,D)
            for (a,l,t,z,u,v,h,g,x,zz,ww),coef in H.items():
                tg=(kind,tag[1],tag[2]+a,tag[3]+l,tag[4]+t)
                K=(k[0]+u,k[1]+v,k[2])
                w=f*coef
                for (A,B,T0,r,s,d,Z,W1,gain),c in tensor(kind,M,K).items():
                    p[tg,A+h,B+g,T0+z,r+y[0],s+y[1],d+y[2]+x,Z+zz,W1+ww,gain]+=w*c
    out=defaultdict(R.zero)
    for k,v in p.items():
        if v:out[k[:-1]]+=R.row(v)*R.covariance(k[-1])
    return {k:v for k,v in out.items()if R.nonzero(v)}

def seeds(N):
    return [u for u in base_rows(3-N)if u[1]in ISET]

def at(N,I,J,col,R=None,rows=None):
    """Return b^5 times the rational period row before global angular transport."""
    if R is None:R=Reduce(6)
    if rows is None:rows=seeds(N)
    return R.finish(I[0],raw(R,N,I,J,rows,col))

def eval_shifts(N,j,kind,m,extra,b,s,t,y,V,U):
    """Evaluate the insertion polynomial at a normalized Dalitz point, pre-averaging."""
    u=U[0]/(1-y[0]);v=V[0]/(1-y[0])
    ans=Q(0)
    for (a,l,d,z,i,k,p,g,w,h,H),f in insertions(N,j,kind,m,extra).items():
        r=f(b)*s**a*(1-s)**l*(1-t)**d*t**z
        if kind==13:r*=v**p*u**g
        else:r*=U[0]**i*U[1]**k*V[0]**p*V[1]**g*y[2]**w*(1-y[0])**h*(1-y[1])**H
        ans+=r
    return ans

