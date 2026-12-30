"""Last-ray GPL representation. G1(w) = Reg G(w;1) with unit endpoint tangents."""
from v20ray import columns,rows,Mat,Q
from functools import lru_cache
from collections import defaultdict
import sympy as s
from v20mzv import hpl
from v20rayform import coefficients

G1=s.Function('G1')

@lru_cache(None)
def gl(w):
    if not w:return s.S.One
    if set(w)<={0,1}:return hpl(len(w))(w)
    return G1(*w)

def close4(L,C,Z,h):
    """Terminal b-integral with real positive crossing at 1 only.
    Prior positive ray charts guarantee analyticity across 1. Split the
    path there, invert x on [1,inf), use tangential composition at 1.
    """
    assert len(L.flags)==1
    a=[s.S.Zero]+[-s.Rational(str(c))for i,c in sorted(L.flags[0])]
    assert all(v<=0 or v==1 for v in a)
    K=h.nrows()-1
    n=L.n
    k0=next((i for i,t in enumerate(h.tolist())if any(t)),K+1)
    if k0>K:return [s.S.Zero]*(K+1)
    H=[columns(h,range(i*n,(i+1)*n))for i in range(L.s)]
    HR=columns(h,range(L.s*n,(L.s+1)*n))*L.P1 if L.r1 else Mat(K+1,n)
    HS=sum(H,Mat(K+1,n))
    B=HR-HS*L.D1
    ans=coefficients(H[0]*L.D0+B,C,Z,K)
    direct=[(v,M,q)for v,M,q in zip(a,L.M,H)]
    reverse=[(s.S.Zero,-L.right,-HS)]+[(1/v,M,q)for v,M,q in direct[1:]]
    def visit(U,r,w):
        d=len(r)+len(w)
        if d:
            c=gl(r[::-1])*gl(w)*(-1)**len(r)
            if c:
                for j,v in enumerate(coefficients(U,C,Z,K-d)):
                    if v:ans[j+d]+=c*v
        if d>=K-k0:return
        for v,M,q in direct:
            u=U*M
            if not d:u+=q
            if u:visit(u,r,w+(v,))
        if not w:
            for v,M,q in reverse:
                u=U*M
                if not d:u+=q
                if u:visit(u,r+(v,),w)
    visit(B,(),())
    return list(map(s.expand,ans))
