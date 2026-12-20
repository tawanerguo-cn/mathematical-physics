"""23 transfer with S6 or S7 depending on the transfer fraction."""
import sys
from functools import lru_cache
from math import comb
from collections import defaultdict
from v20rfthirteen import degree
from v20rfthirteen_chain import factors,solve as fixed
from v20rfthirteen_mv import (setup,clean,zero,Mat,sy,evaluate,plus,W,strong,
    terminal,close,mul,gamma_ratio,valdict)
from v20rfthirteen_tzero import reflect
from v20rfthirteen_tri import b,beam,h
from v20rfbeam_core import angular as kernel

def project(key,data):
    I,p,J=key
    assert p in ((0,4),(2,4)) and set(J)in ({6},{7})
    T=defaultdict(zero);R=defaultdict(list)
    for c,G in data.items():
        for k,X,D,w,idx in G:
            X,D=reflect(X,D)
            i,d,j,f,t=D
            assert t==min(d,f)==-1 and min(i,j)>=0
            x,y,r,s=X
            H=5-degree(I,J,X)
            g=r+1-i-j
            assert g>=0
            for a in range(i+1):
                for z in range(j+1):
                    if not a+z:continue
                    coef=(-1)**(a+z+1)*comb(i,a)*comb(j,z)
                    E=(i-a,d,j-z,f,a+z-1)
                    R[c].append((k,*reflect(X,E),w*coef,idx))
            for l,u,V in factors(i,j):
                assert l<len(I)
                pref=w*b**k*beam.rising(1-b,len(I)-l-1)/h
                for q in range(g+1):
                    m=u+q
                    tag=(3+y-len(I),7+x+y+s-len(I)+m,r-l-m,H,s+1,m)
                    for (dx,dy,ds,dd,de,dk),z in V.items():
                        T[tag,x+2+dx,y+2+dy,s+2+m+ds,dd+d,de+f,len(I)-l-dk]+=z*pref*comb(g,q)
    Y=defaultdict(zero)
    for (tag,x,y,r,d,e,k),w in clean(T).items():
        for (ell,vec),z in kernel(d,e,k):
            Y[tag,ell,plus((x,y,r,0,0,0),vec)]+=w*z
    return clean(Y),R

def solve(key,data,show=True):
    I,p,J=key
    if J==(5,):return fixed(key,data,show)
    ch=J[0];basis=(0,1+p[0]//2)
    assert len(data)==1
    jac,axes,layers,C,Z=setup(ch,(),basis,'23')
    T,R=project(key,data)
    @lru_cache(None)
    def monomial(ex):
        return tuple(p+sum(t*z for t,z in zip(ex,vals))for p,vals in zip(jac,zip(*axes)))
    out=defaultdict(zero)
    for ((m,a,e,H,p0,p1),l,ex),coef in T.items():
        for (q,k,ap,z,t,chi),w in W(H,m,len(J)).items():
            u=monomial((*ex,a,e,z-1-m,k,ap,t,chi,0,p0,p1))
            out[u,2*q+basis.index(l)]+=coef*w
    A={}
    for (u,i),w in clean(out).items():
        if u not in A:A[u]=Mat(7,6)
        assert w.prec>=7
        for k in range(7):A[u][k,i]=w[k]
    total=defaultdict(int)
    for L in layers:
        if not A:break
        if show:print('23 shift',L.j,L.n,len(A),flush=True)
        if L.j!=2:A=strong(A,L,7,1,False,4)
        else:
            V=terminal(A,L)
            if V:
                value=close(L,C,Z,V,show=show)
                for i,z in enumerate(mul(value,gamma_ratio((-2,),(1,)))):total[i-6]+=8*z
    if R:
        P=evaluate((I,(p[0],),J),R,show)
        for j,z in P.items():total[int(j)]+=sy.sympify(z)
    return valdict({i:sy.expand(z)for i,z in total.items()})

if __name__=='__main__':
    from v20rfthirteen_transfer import run
    run(list(map(int,sys.argv[1:]))or [159,155,123,69,63,93,115,149],primitive='moving')
