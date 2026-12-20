"""Build the three-variable primary qQ,gQ detector integrals from 33 CDR tensors."""
from collections import Counter,defaultdict
from functools import lru_cache
from math import comb,factorial
import sympy as s
import json
from v20endface_primary import H,e,x,y,ROOT
from v20endface_pssys import *
from v20endface_phi import ratio
from v20end_barnes import gprod,truncate
r=s.Symbol('r')
def active(v):return {k:t for k,t in v.items() if t}

@lru_cache(None)
def coeffs():
    data=json.loads((ROOT/'results/v20endface_primary33.json').read_text(encoding='utf-8'))
    out=defaultdict(int)
    for key,expr in data['rows']:
        a,b,c,k,i,j=key
        p,q=s.fraction(s.sympify(expr))
        m=int(s.degree(q,x))
        den=s.cancel(q/(1-x-y)**m)
        n=int(s.degree(den,y))
        h=s.cancel(den/y**n)
        assert not h.has(x,y)
        for (l,z,u),v in s.Poly(p,x,y,r).terms():
            out[a,b,c,k,i,j,l,z-n,-m,u]+=s.expand(v/h)
    return active(out)

# Scalar and tensor structures. y integral eliminated analytically.
def projected(g):
    for (a,b,c,k,R,T,i,y0,m,r0),wt in coeffs().items():
        if not k and (not g or b==0):continue
        X=i+1+R+(not g)
        Y=y0+1+T+g
        Z=m+3+c
        B=X+Z+b
        P=2+b+c+R+T
        L,R2=(T,R)if g else(R,T)
        A=P-Y-b
        for j in range(R2+1):
            for l in range(R2-j+1):
                for f in range(2*j+1):
                    p=l+f
                    t=R2+j-p
                    G=1+c+t
                    J=1+1+r0+p+L-j
                    lam=L-j
                    ix=(A,B,B-b)
                    iy=(-lam,G,G+J-lam)
                    assert G+J-lam>=1 and B-b>=1,(ix,iy)
                    mon=(P-1,B-b-1,0,Z-1,X-1,a,0)
                    val=2*wt/H*comb(R2,j)*comb(R2-j,l)*comb(2*j,f)
                    # (-D)_j (-R2)_j / (j! (H)_j).
                    val*=s.rf(L+3*e-j+1,j)/s.rf(H,j)
                    tag=(L,R2,G,J,lam,t,B,b)
                    yield k,a,ix,iy,mon,l,f,lam,tag,val

@lru_cache(None)
def scalar(tag):
    L,R2,G,J,lam,t,B,b=tag
    p=[H+3*e+L,H+R2,G-e,J-lam-4*e,G+J-2*e,B-6*e]
    q=[H,H,J+1+t-2*e,G+J-lam-5*e,B-b-6*e]
    c,key=gprod(p,q)
    assert key==((-5,-1),(-4,1),(2,1)),key
    return c

def stats():
    for g in (False,True):
        rows=list(projected(g))
        print(g,len(rows),'energy',len({r[2] for r in rows}),'response',len({r[3] for r in rows}),flush=True)
        print('energy',sorted({r[2] for r in rows}),flush=True)
        print('response',sorted({r[3] for r in rows}),flush=True)
        print(Counter(min(ratio(scalar(u)))for *_,u,v in rows))

if __name__=='__main__':stats()
