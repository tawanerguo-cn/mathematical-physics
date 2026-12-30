"""Contract row series against the terminal residues without forming dense IBP inverses."""
from v20rvjet_ireduce import parts
from v20rvjet_rat import Mat,Q,Series
from v20rvjet_apush import NQ
from v20raypush import jump
from collections import defaultdict


def add(Y,k,M):
    if not M:return
    if k in Y:Y[k]+=M
    else:Y[k]=M


def step(x,W,m,B):
    v=(-B*x)*Q(1,m)
    y=v
    for k in range(NQ-2):
        v=-(B*v)*W*Q(1,m)
        if not v:break
        y+=v
    return y


def last(E,X):
    M=E.M[2]
    d=M[0].nrows()
    W=sum(M,Mat(d,d))
    B=jump(1,NQ)
    T=defaultdict(dict)
    for (p,k,G),x in X.items():
        if not x.length():continue
        assert len(p)==3
        sg=(-1)**((p[1]+p[2])%2)*Q(2)**p[2]
        for (i,n,u),g in parts(2,p).items():
            C=T[i,n]
            if G not in C:C[G]=Mat(NQ,d)
            A=C[G]
            for h,c in enumerate((x*(sg*g)).coeffs()):
                if c:A[h,k]+=c
    while any(n!=-1 for i,n in T):
        i,n=max(T,key=lambda a:abs(a[1]+1))
        D=T.pop((i,n))
        for G,V in D.items():
            if not V:continue
            L=step(V,M[i] if n<0 else W,n+1,B)
            for j,H in enumerate(M):
                if i==j or not H:continue
                P=L*H
                if not P:continue
                R=[0]*len(M);R[i]=n+1;R[j]=-1
                for (k,m,r),z in parts(2,tuple(R)).items():
                    if (k,m)==(i,n):continue
                    assert abs(m+1)<abs(n+1)
                    add(T[k,m],G,P*z)
    out={}
    for (i,n),D in T.items():
        for G,V in D.items():
            for k,col in enumerate(zip(*V.tolist())):
                if any(col):out[(),k+i*d,G]=Series(list(col),prec=NQ)
    return out
