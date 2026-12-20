"""Drop the maximal 02,13,23,023,0123 sector by angular Gram IBP.
The result of reduce_case has to be divided by 1-b.
"""
from v20cycle import orient,cases,ang,Q
from functools import lru_cache
from collections import defaultdict,Counter
import sympy as sy
x,y,r,s,E,U,R,F,Z,T,W,b=vars0=sy.symbols('x y r s E U R F Z T W b')
T0=x*r*E+x*s*U+r*s*Z
W0=T0+x*y+y*r*R+y*s*F
gU=(T-x*r*E-r*s*Z)/(x*s)
gR=(W-T-x*y-y*s*F)/(y*r)
def gram():
    u=1+E-gR
    v=1+gU-F
    w=E+gU-Z
    return sy.expand(4*E*gU+u*v*w-w**2-u**2*gU-E*v**2)
@lru_cache(None)
def ibp():
    g=gram()
    h=r**2*g/T+r*g/(x*E)
    k=r**2*g.diff(T)+r*g.diff(E)/x
    assert sy.expand(k.subs({z:0 for z in (T,W,E,F,Z)}))==1
    return sy.expand(1-b-h+b*k)
def exponent(z):
    y=z.as_powers_dict()
    a=tuple(int(y[i])for i in vars0)
    v=sy.cancel(z/sy.prod(i**n for i,n in zip(vars0,a)if n))
    assert v.is_Rational
    return a,Q(int(v.p),int(v.q))
@lru_cache(None)
def expand(p):
    return tuple(exponent(u)for u in sy.Add.make_args(sy.expand(p)) if u)
def shift(A,B):
    return tuple(i+j for i,j in zip(A,B))
def lower(X,D,n,a,k):
    E0,H,G,F0,Z0=D
    assert E0==F0==Z0==-1 and min(H,G)>=0
    for key,m in expand(gU**H*gR**G):
        t=key[9]-1;w=key[10]-1
        L=shift(X,key[:4]);A=shift((E0,0,0,F0,Z0),key[4:9])
        P=ibp() if t==w==-1 and A==(E0,0,0,F0,Z0) else 1-b
        for z,v in expand(P):
            i=t+z[9];j=w+z[10]
            B=shift(L,z[:4]);C=shift(A,z[4:9])
            for e,u in expand(T0**max(i,0)*W0**max(j,0)):
                I=(13,)*max(0,-i)+(15,)*max(0,-j)
                D1=shift(C,e[4:9]);X1=shift(B,e[:4])
                p=tuple(q for q,l in enumerate(D1)if l<0)
                yield (I,p,k),(n+z[-1],X1,D1),a*m*v*u
@lru_cache(None)
def reduce_case(key,c):
    assert key[0]==(13,15)
    J,L=orient(key,c)
    ans=defaultdict(lambda:defaultdict(Q))
    for n,X,D,a,i in L:
        for t,u,v in lower(X,D,n,a,J):
            ans[t][u]+=v
    out={}
    for t,V in ans.items():
        A=[(n,x,d,z,L[0][-1])for (n,x,d),z in sorted(V.items())if z]
        if not A:continue
        assert all(sum(X)==-5+2*len(t[0])+len(t[2])for n,X,D,a,i in A)
        assert t[:2]!=((13,15),(0,3,4))
        out[t]=A
    return out
keys=[((13,15),(0,3,4),(5,)),((13,15),(1,2,4),(6,)),((13,15),(1,2,4),(13,)),((13,15),(1,2,4),())]
if __name__=='__main__':
    for k in keys:
        col=4 if k in cases(4)else 1
        for (I,p,J),L in reduce_case(k,col).items():
            print(col,I,p,J,len(L),min(min(D)for n,X,D,a,i in L))
