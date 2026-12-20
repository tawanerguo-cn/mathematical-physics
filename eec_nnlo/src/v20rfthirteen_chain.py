"""A 23 transfer to the inner leg of an 02,23 chain with the S5 denominator.

At fixed x,y,r and z=vy the exterior factor is v(x+rU), giving one
additional angular period B=b int_0^1 U^(2b-1) x/(x+rU)dU.
"""
from collections import defaultdict
from functools import lru_cache
from itertools import product
from math import comb
import sys
from v20rfthirteen import degree
from v20rfthirteen_mv import (initial,geometry,rational,clean,zero,Set,Mat,sy,Q,
    MZV,Stage,eye,deg,strong,terminal,close,mul,gamma_ratio,valdict,single)
from v20rfthirteen_tri import b,beam,h,one
from v20rfthirteen_tzero import reflect
from v20rfbeam_core import angular as kernel
from v20star import pairings

@lru_cache(None)
def factors(i,j):
    # D02-D23, D12-D23 at the shifted centre of p2.
    t=beam.term
    A=beam.plus(t(1,2,3),t(-1,0,3),t(1,1),t(-1,1,4))
    B=beam.plus(t(1,2,4),t(-1,1,4),t(1,0),t(-1,0,3))
    F=[(A,t(1,3))]*i+[(B,t(1,4))]*j
    arr=[]
    for pairs,singles in pairings(tuple(range(i+j))):
        dots=[]
        for k,l in pairs:
            count=int(k>=i)+int(l>=i)
            dots.append(t(2,4)if count==2 else t(2,3)if not count else beam.plus(t(-1),t(1,3),t(1,4)))
        for bits in product((0,1),repeat=len(singles)):
            arr.append((len(pairs),sum(bits),beam.times(*dots,*(F[v][k]for k,v in zip(bits,singles)))))
    return arr

@lru_cache(None)
def weight(k):
    """b integral U^(k+2b)/(x+rU) from 0 to 1."""
    assert k>=-1
    if k==-1:return ((1,-1,0,one),)
    return ((0,0,-1,one/2 if not k else b/(k+2*b)),*(
           (j,x+1,r-1,-w)for j,x,r,w in weight(k-1)))

@lru_cache(None)
def coeffs(k,m):
    T=defaultdict(zero)
    for a in range(m+1):
        for j,x,r,w in weight(k+a):
            T[j,x,r]+=w*(-1)**a*comb(m,a)
    return tuple(clean(T).items())

def projections(key,data):
    I,p,J=key
    assert p==(0,4)and set(J)<={5,13}and J.count(5)==1
    T=defaultdict(zero)
    R=defaultdict(list)
    for c,G in data.items():
        for k,X,D,w,idx in G:
            X,D=reflect(X,D)
            i,d,j,f,t=D
            assert t==-1 and d<0 and min(i,j,f)>=0
            x,y,r,s=X
            H=5-degree(I,J,X)
            g=r+1-i-j
            assert g>=0
            for a in range(i+1):
                for z in range(j+1):
                    if not a+z:continue
                    coef=(-1)**(a+z+1)*comb(i,a)*comb(j,z)
                    R[c].append((k,X,(i-a,d,j-z,f,a+z-1),w*coef,idx))
            for l,u,V in factors(i,j):
                assert l<len(I)
                pref=w*b**k*beam.rising(1-b,len(I)-l-1)/h
                for q in range(g+1):
                    m=u+q
                    tag=(c,3+y-len(I),6+x+y+s-len(I)+m,r-l-m,-J.count(13),0,H)
                    for (dx,dy,ds,dd,de,dk),z in V.items():
                        T[tag,x+2+dx,y+2+dy,s+2+m+ds,dd+d,de+f,len(I)-l-dk,s+1,m]+=z*pref*comb(g,q)
    Y=[defaultdict(zero),defaultdict(zero)]
    for (tag,x,y,r,d,e,k,s,m),w in clean(T).items():
        for (ell,vec),z in kernel(d,e,k):
            for (j,a,h0),u in coeffs(s,m):
                E=(x+a+vec[0],y+vec[1],r+h0+vec[2],*vec[3:])
                Y[j][tag,ell,E]+=w*z*u
    for ((c,m,a,e,i,j,H),l,ex),w in single((I,(1,),J),R).items():
        assert j==-1
        Y[0][(c,m,a-1,e,i,0,H),l,(*ex[:4],ex[4]-1,ex[5])]+=w
    return tuple(map(clean,Y))

@lru_cache(None)
def system(ch=0,J=(),basis=(0,1),kind='x'):
    D,jac,axes=geometry(ch,J,basis)
    if kind=='d'and ch==14:axes[13]=axes[12]
    N=next(iter(D.values())).nrows()
    E={}
    for j,f in enumerate(Set(D).keys):
        M=Mat(2*N,2*N)
        # B(s) with s=r/x, -vr/(1-v+vr) or -vr/(1-vy).
        num=axes[2][j]+(axes[6][j]if kind!='x'else 0)
        den=axes[{'x':0,'d':13,'w':9}[kind]][j]
        end=axes[{'x':4,'d':7,'w':13}[kind]][j]
        for s in range(N):
            for t in range(N):
                M[s,t]=M[s+N,t+N]=D[f][s,t]
            M[s+N,s]+=num-end
            M[s+N,s+N]+=2*(den-num)
        E[f]=M
    Z=MZV(6)
    U=initial(Z,ch,basis)
    C=Mat(U.tolist()+(U*Q(1,2)).tolist())
    layers=[]
    for j in range(3):
        L=Stage(E,tuple(range(j,3)))
        print('chain',j,L.n,L.s,L.r0,L.r1,L.flags,flush=True)
        layers.append(L)
        if j==2:
            L.E=eye(L.dim);L.out=Mat(L.dim,1)
            L.outconn={f:None for f in E if not deg(f)[j]}
        else:
            # Keep both zero eigenspaces. Check that the compressed
            # boundary still recovers the regularized starting value.
            limit=L.P0*C
            E,C=L.advance(C,Z)
            assert L.H0*L.E*C==limit
    return jac,axes,layers,C,Z

def evaluate(key,T,show,ch=0,J=(),basis=(0,1),kind='x'):
    if not any(T):return {}
    jac,axes,layers,C,Z=system(ch,J,basis,kind)
    N=layers[0].n//2
    V={}
    for i,W in enumerate(T):
        for e,A in rational(key,{},ch,jac,axes,basis,W).items():
            if e not in V:V[e]=Mat(7,2*N)
            for j in range(7):
                for k in range(N):V[e][j,k+N*i]=A[j,k]
    for L in layers:
        if not V:return {}
        if show:print('chain integrate',L.j,L.n,len(V),flush=True)
        if L.j<2:V=strong(V,L,7,1,False,3)
        else:
            A=terminal(V,L)
            if not A:return {}
            value=close(L,C,Z,A,show=show)
            return valdict({i-6:8*z for i,z in enumerate(mul(value,gamma_ratio((-2,),(1,))))})

def solve(key,data,show=True):
    I,p,J=key
    if p==(3,4):
        from v20rfthirteen_chain3 import solve
        return solve(key,data,show)
    return evaluate((I,(1,),()),projections(key,data),show)

if __name__=='__main__':
    from v20rfthirteen_transfer import run
    run(list(map(int,sys.argv[1:]))or [81,75,38],primitive='chain')
