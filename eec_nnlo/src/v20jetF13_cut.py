"""IBP on two alternate three-propagator cuts in the four-leg jet."""
from v20jetF13_partition import rows,oriented
import sympy as sy
from collections import defaultdict
from functools import lru_cache
a,c,d,e,b,Q,V=sy.symbols('x y r s b Q V')
@lru_cache(None)
def source():
    T=defaultdict(list)
    for cat,I,p,J,k,X,D,z in rows():
        if len(p)<3:continue
        if p==(1,2,4):
            X,D=oriented((),X,D)
            p=(0,3,4)
        T[p,len(I)].append((X,D,sy.Rational(str(z))*b**k,J))
    return T

def sample(p,xx):
    x,y,r,s=xx
    t=(Q-x*y-V)/(y*r)
    l=V/((r if p==(0,1,3)else x)*s)
    if p==(0,1,3):G=l*(t-1-l)
    else:G=t*l*(1-t-l)
    g=sy.cancel(G/V)
    def term(n):
        return sy.expand(sum(z*x**X[0]*y**X[1]*r**X[2]*s**X[3]*t**D[2]*
                          l**(D[4] if p==(0,1,3)else D[1])/
                          (1 if not J else x+r if J==(5,) else x+r+s) for X,D,z,J in source()[p,n]))
    num=sy.expand(((term(2)+term(3).diff(Q))*g+(b-1)*term(3)*g.diff(Q)).subs(Q,0))
    g=g.subs(Q,0)
    # P(V) V^(b-2) g^(b-2) ; differentiate V^(b-1+i) g^(b-1).
    k=sy.degree(g,V)
    while sy.degree(num,V)>=k:
        l=sy.degree(num,V)-k
        r=sy.expand(V**l*((b-1+l)*g+(b-1)*V*g.diff(V)))
        t=sy.cancel(sy.LC(num,V)/sy.LC(r,V))
        num=sy.collect(sy.expand(num-t*r),V,sy.cancel)
    return sy.factor(num),sy.factor(g)
if __name__=='__main__':
    for p in ((0,1,3),(0,3,4)):
        print(p,sample(p,[sy.Rational(i,10) for i in (1,2,3,4)]))
