"""Collect external derivatives first, sharing the loop Taylor polynomial across the group."""
from v20rnags00_beta import *
from v20r00_taylor import masks,base,external,loop,average,addto
from v20rmv_pinch import normalize,compress
from collections import defaultdict
from math import factorial
common=Poly([2,3,1])
def compact(lo,B):
    if len(B)<90000:return compress(lo,B)
    G=list(Qctx.gens())
    x,y,m,t,c,p=G[:6]
    for j,P in ((5,x+y),(4,1-t),(2,1-x-y)):
        if not B:break
        d=B.degrees()[j]
        if not d:continue
        if len(B)*comb(d+len(P)-1,len(P)-1)>1600000:continue
        U=G.copy();U[j]=P
        C=B.compose(*U)
        if len(C)<len(B):B=C
    return lo,B
def laurent(T):
    if not T:return None
    lo=tuple(map(min,zip(*(p[:8]for p in T))))+(0,)*5
    U={}
    for p,v in T.items():
        for j,q in enumerate(v.coeffs()):
            if q:U[tuple(i-k for i,k in zip(p,lo))+(j,)]=q
    if U:return lo,Qctx.from_dict(U)

@lru_cache(None)
def kernel(N,h,nu,j):
    out={}
    for r in range(h+1):
        for l in range(2*(h-r)+1-nu):
            if (l+nu)%2:continue
            A=average(h-r,l+nu)
            if not A:continue
            for e,v in loop(N,j,r,l).items():
                for w,z in A.items():
                    a,t=divmod(z.u*common,z.v)
                    assert not t
                    p=plus(e,w+(0,)*8)
                    addto(out,p,a*(v*Q((-1)**j,factorial(j))))
    return laurent(out)

def ext_blocks(N,T,n):
    by=defaultdict(dict)
    for (c,E,nu,d),v in T.items():
        if E[0]>n:continue
        for h,w in enumerate(v.coeffs()):
            if w:by[E,d][(0,)*8+nu+(h,)]=w
    U=defaultdict(list)
    for (E,d),terms in by.items():
        q=Qctx.from_dict(terms)
        e=E[0];p=[e+2,e+2]+[0]*6
        Q0=tuple((m,i)for m,i in zip(masks[1:],E[1:])if i and m<13)
        assert E[8:]==(0,0)
        for m,k in Q0:
            for j,l in enumerate(base[m]):p[j]+=k*l
        p=tuple(p)
        for r in range(n-e+1):
            for l in range(2*(n-e-r)+1):
                z=external(Q0,r,l)
                if not z:continue
                a=tuple(map(min,zip(*z)))
                W=Qctx.from_dict({tuple(i-j for i,j in zip(k,a))+(0,)*6:v for k,v in z.items()})
                U[d,n-e-r,l].append((plus(a,p)+(0,)*5,q*W))
    return U

def parent_fast(N,T,n):
    U=ext_blocks(N,T,n)
    V=defaultdict(list)
    while U:
        (d,h,l),t=U.popitem()
        lo,B=normalize(t)
        if not B:continue
        lo,B=compact(lo,B)
        if not B:continue
        for j in range(2*h-l+1):
            Z=kernel(N,h,l,j)
            if not Z:continue
            p,g=Z
            W=B*g
            k=d+j;v=plus(lo,p)
            while V[k] and 2*len(W)>=len(V[k][-1][1]):
                v,W=normalize([V[k].pop(),(v,W)])
            if W:V[k].append((v,W))
    D={}
    while V:
        a,t=V.popitem()
        lo,B=normalize(t)
        if B:D[a]=compact(lo,B)
        report('polynomial',a,len(B),len(D[a][1])if a in D else 0)
    return D

