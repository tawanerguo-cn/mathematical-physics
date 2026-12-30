"""Four-body phase-space coordinates for K3q;4 with a squared 3-leg mass.
The other masses are Q=1 and, optionally, the plus fraction of that cluster.
All polynomial coefficients before angular averaging are integers.
"""
from collections import defaultdict,Counter
from functools import lru_cache
from itertools import combinations
from v20jet4 import series
from v20input import results

def groups():
    for i,(I,J,P) in enumerate(series()):
        if tuple(I) in ((7,7,15),(7,7,15,15),(13,13,15),(13,13,15,15)):
            assert J in ([],I[:1])
            yield i,I,J,P

def geometry(I,J,X,D):
    # internal legs A,B,C, external leg W, in that order
    n=len(I)-2
    d02,d03,d12,d13,d23=D
    d01=n-1-sum(D)
    m=(1+X[0]-d01-d02-d03,1+X[1]-d01-d12-d13,
       X[2]-d02-d12-d23,X[3]-d03-d13-d23)
    if I[0]==7:
        a=(d12,d02,d01);k=(d03,d13,d23);M=m[:3];w=m[3]
    else:
        a=(d23,d03,d02);k=(d01,d12,d13);M=m[0],m[2],m[3];w=m[1]
    A=sum(a);B=sum(k)
    alpha=A+sum(M)-len(J);beta=1+B+w
    assert min(M+k+(alpha,beta))>=0 and sum(M)+w==3+len(J)
    return (I[0],n,alpha,beta,A),a,M,k

# Monomials in (v,u,t,y0,y1,y2,z0,z1,1/(2h)).
# I= 7: v=V0, u=V1.  I=13: v=V0/z0, u=U0/z0.
def plus(*ps):
    w=Counter()
    for p in ps:w.update(p)
    return {m:d for m,d in w.items()if d}
def mul(*ps):
    w=unit
    for p in ps:
        g=defaultdict(int)
        for a,d in w.items():
            for b,e in p.items():g[tuple(i+j for i,j in zip(a,b))]+=d*e
        w={m:d for m,d in g.items()if d}
    return w
def scale(p,n):return {m:d*n for m,d in p.items() if d*n}
def minus(p,q):return plus(p,scale(q,-1))
def var(i,p=1):return {tuple(p*int(k==i) for k in range(9)):1}
unit=var(-1)
v,u,t,y0,y1,y2,Z0,Z1,cov=[var(j)for j in range(9)]
y=[y0,y1,y2]
def pair(i,j):return {} if i==j else y[3-i-j]

@lru_cache(None)
def tensor(kind,M,k):
    den=minus(unit,t)
    if kind==7:
        assert sum(k)<=2
        V=[v,u,minus(unit,plus(v,u))]
        Z=[Z0,Z1,minus(unit,y2)]
        U=[plus(mul(minus(t,den),x),mul(den,z)) for x,z in zip(V,Z)]
        p=mul(*(x for x,n in zip(V+U,M+k)for _ in range(n)))
        if sum(k)==2:
            i,j=[i for i,n in enumerate(k)for _ in range(n)]
            gij=minus(mul(Z[i],Z[j]),scale(pair(i,j),2))
            ai,aj=[minus(Z[l],scale(V[l],2)) for l in (i,j)]
            c=mul(t,den,cov,minus(gij,mul(ai,aj)))
            p=plus(p,mul(c,*(x for x,n in zip(V,M)for _ in range(n))))
        return p
    assert kind==13
    # Rotate the triangle around k0. There is only one transverse unit
    # vector shared by legs 1 and 2; both its first and third moments vanish.
    m=M+k
    a=mul(y2,var(6,-1));d=minus(minus(unit,y1),scale(a,2))
    def legs(w):
        A=mul(w,Z0);B=plus(a,mul(d,w))
        return [A,B,minus(unit,plus(A,B))]
    f=legs(v)+legs(u)
    labels=[j for j,n in enumerate(m)for _ in range(n)]
    trans=[j for j,l in enumerate(labels)if l%3!=0]
    assert len(trans)<=3
    p=mul(*(f[j]for j in labels))
    if len(trans)>=2:
        gain=mul(cov,y0,y1,y2,var(6,-2))
        nn=scale(mul(v,minus(unit,v)),4)
        ww=scale(mul(u,minus(unit,u)),4)
        nw=scale(minus(plus(v,u),plus(scale(mul(v,u),2),den)),2)
        for i,j in combinations(trans,2):
            xi,xj=labels[i],labels[j]
            sign=1 if xi%3==xj%3 else -1
            corr=(nn,nw,ww)[xi//3+xj//3]
            q=mul(gain,corr,*(f[l] for k,l in enumerate(labels) if k!=i and k!=j))
            p=plus(p,scale(q,sign))
    return p

if __name__=='__main__':
    for i,I,J,T in groups():
        cnt=Counter();nterms=0
        for c,j,X,D,p,q in T:
            ttag,a,M,k=geometry(I,J,X,D)
            P=tensor(I[0],M,k)
            cnt.update(P.keys());nterms+=len(P)
        print(i,len(T),len(cnt),nterms,[(min(r),max(r))for r in zip(*cnt)])
