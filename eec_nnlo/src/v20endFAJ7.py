"""Residues on J7=A=B=H=0 after adjoining one outer angular pole."""
from v20endFAang import groups,Q
from collections import defaultdict,Counter
import sympy as sy
x,u,v,b=sy.symbols('x u v b')
def allcuts():
    T=defaultdict(Q)
    # r=1, y=-(1+x), E=(1+x)u, s=(1+x)v. Use s times 03 or 23 as normal coordinate.
    for c,j,X,D,n,d in groups()[61][2]:
        e,g,l,f,k=D
        if min(g,k)>=0:continue
        assert -1==min(g,k)
        i=int(k<0)
        m=g if i else k
        a,h,r,s=X
        assert a+h+r+s==2
        T[c,i,j,a+l+f+(m if not i else 0),h+s+e-f,s-m-f,e+f+m,l]+=Q(n*(-1)**((h+f+m)%2),d)
    out=defaultdict(int)
    for (c,i,j,a,h,s,p,l),z in T.items():
        if z:out[c,i]+=sy.Rational(str(z))*b**j*x**a*(1+x)**h*v**s*u**p*(u-1)**l
    return out
if __name__=='__main__':
    for key,z in sorted(allcuts().items()):
        print(key,sy.factor(z),flush=True)
