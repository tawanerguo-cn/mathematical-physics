"""Assemble the angular polynomial in the flat coordinate before the incomplete beta."""
from v20rnags00_beta import *
from v20jthirteen_fast import compact2
from v20rmv_pinch import Qctx,mono
from functools import lru_cache

def physical(V,lo,cap):
    # x=f, y=1-f, a=lambda, d=1-lambda in this temporary polynomial ring.
    G=list(Qctx.gens())
    f,g,m,t,c,P,L,B,A,aa,u,zz,E,z=G
    assert not any(lo[6:])
    p=min(lo[0],lo[1]);q=min(lo[3],lo[4])
    L0=(p,p,lo[2],q,q,lo[5]+lo[0]+lo[1],0,0,0,0,0,0,0)
    trunc=u**(cap+1)
    V=V%trunc
    D=[P*f,P*g,m,t,c,P,L,B,A,B-g*u,u,L-f*u,E,z]
    def pull(ex):
        return V.compose(*[D[i]for i in ex]) % trunc
    W=pull(range(14))*f**(lo[0]-p)*g**(lo[1]-p)*t**(lo[3]-q)*c**(lo[4]-q)
    W+=pull((1,0,2,4,3,5,6,7,12,11,10,9,8,13))*g**(lo[0]-p)*f**(lo[1]-p)*c**(lo[3]-q)*t**(lo[4]-q)
    # Substitutions within the numerator only. Leave the common Laurent powers in L0.
    for j,F in ((1,1-f),(4,1-t),(2,1-P)):
        if not W or W.degrees()[j]==0:continue
        if len(W)*(1+W.degrees()[j])>1600000:continue
        H=G.copy();H[j]=F
        T=W.compose(*H)
        if len(T)<=len(W):W=T
    return W,L0
@lru_cache(None)
def moments(a,rx,ry,n):
    out=[]
    scale=poch(a,-1)*beta/R(Poly([2,3,1]))/(n+1)
    for (col,L,D),v in ints(rx-n,ry+1).items():
        r=v*scale
        if not r:continue
        assert r.val()>=0
        q=Series(r.u.coeffs(),prec=8)/Series(r.v.coeffs(),prec=8)
        out.append((col,L+n+1,D,q))
    return out
def packed(Y,piv,cap):
    U=Pack(triangle,(),piv,7)
    D=connection(U)
    A={}
    @lru_cache(40000)
    def key(a,aa,bb,M,R,m,t,c,L,J):
        H=2*a-5-aa-bb-M
        return U.conv((J,L,m,c,t,R-L-J,0,0,bb,M+2,aa,H,-a),True)
    for a,(lo,V)in Y.items():
        F,lo0=physical(V,lo,cap)
        if not F:continue
        G=defaultdict(dict)
        for e,v in F.terms():
            ee=tuple(map(int,e))
            if ee[-1]<8:G[plus(ee[:-1],lo0)][ee[-1]]=v
        report('physical',a,len(V),len(F),len(G))
        del F
        while G:
            row,z=G.popitem()
            rx,ry,m,t,c,P,L,J,aa,null,n,null2,bb=row
            assert not null and not null2
            w=Series([z.get(i,Q(0))for i in range(max(z)+1)],prec=8)
            for col,h,k,q in moments(a,rx,ry,n):
                inds=key(a,aa,bb,L+J+n,P,m,t,c,L+h,J+k)
                a0=A.get(inds)
                if a0 is None:a0=A[inds]=[None,None]
                a0[col]=w*q if a0[col]is None else a0[col]+w*q
        report('intermediate',len(A))
    data={}
    while A:
        k,row=A.popitem()
        if not any(t is not None and t.length()for t in row):continue
        V=data[k]=Mat(8,2)
        for j,q in enumerate(row):
            if q is not None:
                for i,v in enumerate(q.coeffs()):V[i,j]=v
    key.cache_clear()
    report('assembled',len(data))
    return D,data

