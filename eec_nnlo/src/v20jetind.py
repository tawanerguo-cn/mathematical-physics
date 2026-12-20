"""K3q;4, singleton powers of 012 and 013. Factorized angular reduction."""
from itertools import product
from collections import Counter,defaultdict
from functools import lru_cache
from v20jet4 import series,Poly,Q,results,colors
# Rational powers in t,Y,R,1+R,R+A,S,1+S,S+B,T. A=Y, B=Y or t.
@lru_cache(None)
def leg(d,e):
    # Before multiplying R^(2b): a scalar coefficient times P or G_X/G_Y.
    if d>0 and e>0:raise ValueError((d,e))
    if (d,e)==(0,0):return [(0,0,0,-1,0,0,-1)]
    if (d,e)==(-1,0):return [(-1,0,-1,0,0,-1,1)]
    if (d,e)==(0,-1):return [(1,-1,0,0,0,-1,1)]
    if e==1:
        assert d in (-1,0)
        return [(-i,b,a,r,u,l,f)for i,a,b,r,u,l,f in leg(e,d)]
    if (d,e)==(1,0):
        return [(0,0,2,-1,0,0,-1),(0,1,1,-2,1,0,1)]
    if (d,e)==(1,-1):
        return [(1,-1,1,-1,0,-1,-1),(0,-1,1,-1,0,0,1)]
    raise ValueError((d,e))

def tensor(D):
    a,d,b,e,m=D
    if not m:return [(a,b,d,e,Q(1))]
    assert m==1
    out=Counter()
    out[a+1,b,d,e]=Q(1);out[a,b,d+1,e]=Q(1)
    for i,j,s in [(0,0,1),(1,0,1),(0,1,-1)]:
        for k,l,t in [(0,0,1),(1,0,1),(0,1,-1)]:
            out[a+i,b+j,d+k,e+l]+=Q(-s*t,2)
    return [(*k,v)for k,v in out.items()if v]

def read():
    T={tuple(J):P for I,J,P in series() if I==[7,11]}
    assert set(T)=={(),(7,),(7,11)} and sum(map(len,T.values()))==1730
    return T

@lru_cache(None)
def expand(J,X,D):
    a,b,r,s=X
    out=defaultdict(Q)
    for da,db,dc,dd,p in tensor(D):
        for (i,x,y,A,B,C,f),(j,u,v,E,F,G,g) in product(leg(da,db),leg(dc,dd)):
            m,n=x+u+a+2,y+v+b+2
            if i<0 or (i==0 and j<0):m,n=n,m;i,j=-i,-j
            assert i>=0
            key=(m,n,r+A+1,B-J.count(7),C,s+E+1,F-J.count(11),G,-5)
            out[j<0,2*i+abs(j),key]+=f*g*p
    return {k:v for k,v in out.items() if v}

def angular(T):
    out=defaultdict(Poly)
    for J,P in T.items():
        for c,k,X,D,p,q in P:
            wt=Poly([0]*k+[Q(p,q)])
            for (opp,i,key),z in expand(J,tuple(X),tuple(D)).items():out[opp,(J,c),i,key]+=wt*z
    return {k:v for k,v in out.items() if v}

if __name__=='__main__':
    T=read();M=angular(T)
    print(len(M),Counter((o,i)for o,c,i,key in M))
    print([(min(k),max(k))for k in zip(*(key for o,c,i,key in M))])
    print(Counter((c,i,o)for o,c,i,key in M))
