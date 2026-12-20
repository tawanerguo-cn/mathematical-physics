"""Logarithmic integration of the non-Abelian triple gluon-jet kernels."""
from v20kq import *
from v20endface_nonab import kernels,t,r,e
import sympy as s
def nonabelian():
    Y,R,B=s.symbols('Y R b')
    X=1-Y-R
    factors=(X,Y,R,1-X,1-Y,1-R)
    out=defaultdict(Poly)
    def add(c,j,value):
        num,den=s.fraction(s.cancel(value))
        a,L=s.factor_list(den,Y,R)
        d=[0]*6
        for p,k in L:
            for i,u in enumerate(factors):
                if s.expand(p-u)==0 or s.expand(p+u)==0:
                    if s.expand(p+u)==0:a*=(-1)**k
                    d[i]-=k;break
            else:raise ValueError((p,k))
        for (y,u,b),w in s.Poly(num/a,Y,R,B).terms():
            ex=shift(tuple(d),(0,y,u,0,0,0))
            out[c,j,ex]+=Poly([0]*b+[Q(str(w))])
    H=1+B
    for c,name in enumerate(('Af','AA','Ff')):
        if name=='Ff':
            f=-3-e+(1-t)*(-2+4/(1-e))
            g=2*(1+t**2-(t+2*r*(1-r)*(1-t)**2)/(1-e))
        else:f,g,*_=kernels(name)
        # y=t,r=(old y) for PS; r=t,y=(old y) in SS and D.
        def sub(F,leg):
            return F.subs({e:-B,r:X/(1-leg),t:leg},simultaneous=True)
        add(c,1,-2*H**2*X*Y/(1-R)*sub(f,R))
        add(c,2,4*H**2*X*Y/(1-Y)*sub(f,Y))
        add(c,0,2*H**2*X*Y/R*sub(g,R))
        if name=='AA':add(c,1,3*B*H**3*(1-B)*X*Y)
        if name=='Ff':add(c,1,6*B*H**2*(H-2)*X*Y)
    return {k:q for k,q in out.items()if q}
