"""Analytically integrate the 23 Schwinger variable when 23 is disjoint from 01."""
from math import factorial
from functools import lru_cache
from collections import defaultdict
from v20jseven_path import *
from v20tree import make

@lru_cache(None)
def weight(n,a):
    # b*B(a+1,-n-1-a+b), with the removable b pole already cancelled.
    v=Rat([factorial(a)])
    assert a>=0
    for i in range(1,a+2):
        if -n-i:v/=Rat([-n-i,1])
    if not 1<=-n<=a+1:v*=Rat([0,1])
    return v

def substitution(D,E,variables):
    x,y,r,s,u=ring().gens()[:5]
    h=1+u
    def transform(k):
        m=deg(k)[2]
        if not m:return [(pp(k),1)]
        assert m==1
        P=pp(k);f=P.derivative(2)
        return [((P-r*f)*h+r*f,1),(h,-1)]
    return change(D,E,transform,[(h,-1)],variables)

def collapse(k,col,order=None,squeeze=True):
    I,p,J=k
    assert p==(4,)
    x,y,r,s,u=ring().gens()[:5];w=ring().gens()[11]
    B=(1+u)*r+s;P=(1+u)*(x+y)+B;W=P+w*B
    U,F,_=make(I,p)
    assert U==(x+y)*W and F==P*W
    D={f:exact(t)for f,t in initial(*k).items()}
    K=Set(D)
    iq=K.lookup[fkey(w)];iw=K.lookup[fkey(W)]
    assert int(D[K.keys[iw]][0,0])==-1
    H={f:identity(1)*int(M[0,0])for f,M in D.items()}
    del H[K.keys[iq]],H[K.keys[iw]]
    expand(H,P,identity(1),-1)
    expand(H,B,sparse(1))
    G=Set(H)
    raw=K.input(*k,(*order,11),col)if order is not None else {}
    out=defaultdict(Rat)
    degrees=[]
    for f in G.keys:
        degree,={sum(m[:4])for m,c in f}
        degrees.append(degree)
    if order is not None:
        gauge,=set(range(4))-set(order)
        axis=G.lookup[fkey(ring().gens()[gauge])]
    active={i:G.lookup[f]for i,f in enumerate(K.keys)if i not in(iq,iw)}
    A=G.product([(P,1)]);C=G.product([(B,-1)])
    for v,g in raw.items():
        a=v[iq];n=v[iw]
        q=[0]*len(G.keys)
        for i,j in active.items():q[j]=v[i]
        val=mul(power(A,n+a+1),power(C,a+1))
        t=list(plus(tuple(q),val[1]))
        # summands() fixed one energy to unity. Restore its degree before
        # changing r -> r/(1+u) or choosing another gauge on the u face.
        t[axis]+=-4-sum(z*d for z,d in zip(t,degrees))
        out[tuple(t)]+=Rat(g.coeffs())*weight(n,a)*val[0]
    H={f:exact(t)for f,t in H.items()}
    E={q:g for q,g in out.items()if g};var=tuple(range(5))
    if squeeze:
        if order is None:
            H,E=substitution(H,{(-1,)*len(H):Rat([1])},var);E={}
        else:H,E=substitution(H,E,var)
    return H,E,var

