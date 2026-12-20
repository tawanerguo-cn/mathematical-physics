"""Schwinger/Wishart transform of six PP interferences, physical-dimensional integrator."""
from v7ward_six import rows, old, json, ROOT
from itertools import product
from math import comb,factorial as fac
from functools import cache
from v4r_fan import minimal,split
import numpy as np

def graph(ij):
    r,d=rows(*ij)
    ax=tuple(i for i,k in enumerate([17,18,13,14]) if k in d)
    return r,d.count(29),d.count(30),ax

@cache
def rec(S):
    if not S:return ((),)
    a,b=S[0][:2]
    i=max(range(len(a)),key=lambda k:a[k]-b[k])
    j=min(range(len(a)),key=lambda k:a[k]-b[k])
    assert a[i]>b[i] and a[j]<b[j]
    ans=[]
    for i,j in ((i,j),(j,i)):
        R=tuple(filter(bool,(minimal(split(W,i,j)) for W in S)))
        ans.extend(((i,j),)+t for t in rec(R))
    return tuple(ans)

def support(M,ax,extra=False):
    X,P,Q,p,q,r,s=M
    O=X*0
    D=[O]+[M[3+i]for i in ax]
    D+=[M[3+i]+M[3+j]+(P if i+j in (1,5) else O)for i in ax for j in ax if i<j]
    C=[O]
    if 2 in ax:C.extend([r,r-X+P])
    if 3 in ax:C.extend([s,s-Q+P])
    return [[X,P],[Q,P],D,C]+([[O,r,s]] if extra else [])

def fan(ax,extra=False):
    n=2+len(ax)
    for xy in ((0,1),(0,2),(1,2)):
        for signs in product((1,-1),repeat=len(ax)):
            m=np.zeros((7,n),int)
            m[xy+tuple(i+3 for i in ax),:]=np.diag((1,1)+signs)
            S=tuple(filter(bool,(minimal(tuple(tuple(x) for x in t)) for it,t in enumerate(support(m,ax,extra))if not(extra==3 and it==2))))
            for it in rec(S):
                M=m.copy()
                for i,j in it:M[:,i]+=M[:,j]
                for it,t in enumerate(support(M,ax,extra)):
                    if extra==3 and it==2:continue
                    assert np.any(np.all(np.array(t)==np.min(t,axis=0),axis=1))
                yield M

from collections import defaultdict,Counter
from mi3_reduce import add,mul,inv,scale,shift,Q,ZERO,serial
def resolve(ax,a,b,c,m,l,i,j):
    for k,t in enumerate((i,j)):
        if t==0:continue
        ia=int(k==0);ib=1-ia
        if k in ax:
            yield from resolve(tuple(v for v in ax if v!=k),a,b,c,m,l,i-ia,j-ib)
            return
        if k+2 in ax:
            yield from resolve(ax,a+ia,b+ib,c,m,l,i-ia,j-ib)
            yield from resolve(ax,a,b,c,m+1,l+1,i-ia,j-ib)
            for A,K,w in resolve(tuple(v for v in ax if v!=k+2),a,b,c,m,l,i-ia,j-ib):
                yield A,K,-w
            return
    yield ax,(a+i-ax.count(0)-ax.count(2),b+j-ax.count(1)-ax.count(3),c,m,l,i,j),1

@cache
def decomp(ij,divide=True):
    r,n,v,axes=graph(ij)
    tab=defaultdict(lambda:defaultdict(lambda:ZERO))
    for (a,b,c,m,t,i,j,g),num,den in r:
        assert g==-2 and t>=i+j
        for l in range(t-i-j+1):
            if divide:rr=resolve(axes,a-i,b-j,c,m,l,i,j)
            else:rr=[(axes,(a-axes.count(0)-axes.count(2),b-axes.count(1)-axes.count(3),c,m,l,i,j),1)]
            for ax,(u,w,d,y,L,I,J),coef in rr:
                f=scale((Q(num),Q(den)),coef*(-1)**l*comb(t-i-j,l))
                f=mul(f,mul(shift(1,L-2),inv(shift(3,L+I+J-2-len(ax)))))
                for k in range(min(I,J)+1):
                    h=scale(mul(f,shift(1,I+J-k)),(-1)**k*comb(I,k)*comb(J,k)*fac(k))
                    key=u,w,d,y,L,I-k,J-k,k
                    tab[ax][key]=add(tab[ax][key],h)
    return {ax:serial(T)for ax,T in tab.items() if serial(T)}

def chart(ij,ax,M,T):
    _,n,v,_=graph(ij)
    X,P,Q,p,q,rr,s=M
    U,V,D,C=[np.min(t,axis=0)for t in support(M,ax)]
    Dp=np.minimum.reduce([rr,q+P,s,0*s]);Dq=np.minimum.reduce([s,p+P,rr,0*s])
    b=M.sum(axis=0)+2*(X+Q)+P-n*U-v*V-D+C
    slope=2*(X+Q+P)-D-C
    I=[b+a*X+bb*Q+c*(X+Q)+m*P-l*C+(Dp-D)*i+(Dq-D)*j+(P-D)*k for (a,bb,c,m,l,i,j,k),_,_ in T]
    assert np.all(slope>=0)
    out=np.min(I,axis=0)
    assert np.all((out>0)|(slope>0))
    return out,slope


def dual(ij):
    for ax,T in decomp(ij).items():
        neg=tuple(i for i in ax if i>=2)
        pos=sum(1<<i for i in ax if i<2)
        assert all(i+j<=1 and k==0 for (_,_,_,_,_,i,j,k),n,d in T) if pos else True
        for mode in ([3,4] if pos==3 else [pos]):
            yield neg,mode,T

def dualchart(ij,ax,M,T,mode):
    _,n,v,_=graph(ij)
    X,P,Q,p,q,rr,s=M
    U,V,D,C,G=[np.min(t,axis=0)for t in support(M,ax,True)]

    assert np.any(np.all(np.array([rr,s,0*s])==G,axis=1))
    b=M.sum(axis=0)+2*(X+Q)+P-n*U-v*V+C
    slope=2*(X+Q+P)+D-C if mode==0 else 2*(X+Q+P)-C
    if mode==0:b=b-D;slope=slope-2*D
    elif mode in (1,2):b=b-G;slope=slope-D
    elif mode==3:b=b-P;slope=slope+P-2*G
    elif mode==4:b=b-2*G+D;slope=slope-D
    I=[b+a*X+bb*Q+c*(X+Q)+m*P-l*C+(G-D)*(i+j)+(P-D)*k for (a,bb,c,m,l,i,j,k),_,_ in T]
    assert np.all(slope>=0)
    out=np.min(I,axis=0)
    assert np.all((out>0)|(slope>0))
    return out,slope

if __name__=='__main__':
    for ij in [(0,4),(1,3),(1,4),(2,3)]:
        for ax,mode,T in dual(ij):
            w=[dualchart(ij,ax,M,T,mode)for M in fan(ax,3 if mode==3 else True)]
            print(ij,ax,mode,len(T),len(w),Counter((int(sum(b<=0)),int(min(b)))for b,d in w))

def projective(ax,mode):
    if ax!=(2,3):yield from fan(ax,True);return
    for xy in ((0,1),(0,2),(1,2)):
        for pivot in range(3):
            A=np.zeros((3,4),int)
            A[[i for i in range(3) if i!=pivot],2:]=np.eye(2,dtype=int)
            m=np.zeros((7,4),int)
            m[list(xy),:2]=np.eye(2,dtype=int)
            m[5:]=A[1:]-A[0]
            S=tuple(filter(bool,(minimal(tuple(tuple(x) for x in t)) for it,t in enumerate(support(m,ax,True)) if not(mode==3 and it==2))))
            for path in rec(S):
                M=m.copy()
                for i,j in path:M[:,i]+=M[:,j]
                for it,t in enumerate(support(M,ax,True)):
                    if mode==3 and it==2:continue
                    assert np.any(np.all(np.array(t)==np.min(t,axis=0),axis=1))
                yield M
