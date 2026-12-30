"""Exact five-variable change of integration variables, including its orientation."""
from flint import fmpq_mpoly_ctx
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from v20endFAstar import back,orig,inverse,jacobian,density,check
from itertools import permutations
from math import prod

C=fmpq_mpoly_ctx.get(tuple('xgltv'))
def aspoly(x):return x if hasattr(x,'context')else C.constant(x)
class Rat:
    def __init__(self,x,d=1):
        self.top,self.bottom=[aspoly(x)],[aspoly(d)]
    @property
    def x(self):return prod(self.top,start=C.constant(1))
    @property
    def d(self):return prod(self.bottom,start=C.constant(1))
    @classmethod
    def short(cls,x,d):
        g=x.gcd(d)
        return cls(x//g,d//g)
    @classmethod
    def factored(cls,x,d):
        obj=cls.__new__(cls)
        obj.top=x
        obj.bottom=d
        return obj
    @staticmethod
    def cast(x):return x if isinstance(x,Rat)else Rat(x)
    def __add__(self,y):
        y=Rat.cast(y)
        return Rat.short(self.x*y.d+self.d*y.x,self.d*y.d)
    __radd__=__add__
    def __neg__(self):return self*(-1)
    def __sub__(self,y):return self+(-y)
    def __rsub__(self,y):return -self+y
    def __mul__(self,y):
        y=Rat.cast(y)
        return Rat.factored(self.top+y.top,self.bottom+y.bottom)
    __rmul__=__mul__
    def __pow__(self,n):
        if n<0:return Rat.factored(self.bottom*(-n),self.top*(-n))
        return Rat.factored(self.top*n,self.bottom*n)
    def __truediv__(self,y):return self*(Rat.cast(y)**-1)
    def __rtruediv__(self,y):return (self**-1)*y
    def __eq__(self,y):
        from collections import Counter
        def factors(P):
            v=1
            fs=Counter()
            for z in P:
                p,qs=z.factor()
                v*=p
                for q,d in qs:fs[str(q)]+=d
            return v,fs
        y=Rat.cast(y)
        return factors(self.top+y.bottom)==factors(self.bottom+y.top)
def verify():
    Z=tuple(map(Rat,C.gens()))
    A=tuple(Rat.short(f.x,f.d)for f in back(Z))
    assert inverse(A)==Z and back(inverse(Z))==Z
    w,r,p=density(Z)
    u,v,z=orig(A)
    J=jacobian(Z)
    assert (w,r,p)==(J*u,v,z)
    M=[[f.x.derivative(i)*f.d-f.x*f.d.derivative(i)for i in range(5)]for f in A]
    det=C.constant(0)
    for k in permutations(range(5)):
        sign=(-1)**sum(x>y for i,x in enumerate(k)for y in k[i+1:])
        det+=sign*prod(M[i][j]for i,j in enumerate(k))
    F=Rat(det,prod(f.d**2 for f in A))
    assert F==J or F==-J
    return 1 if F==J else -1
if __name__=='__main__':
    print('orientation',verify())
    print('point checks',check())
