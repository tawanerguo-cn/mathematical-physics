"""Collect the primary sphere in an independent basis of scalar angular integrals.

Recurrences use exact rational functions. Scalar pair moments are kept intact,
so nearly proportional time-like lines do not introduce any Gram denominator.
"""
from flint import fmpq_mpoly_ctx,fmpq
from pathlib import Path
from functools import lru_cache
from fractions import Fraction
from types import FunctionType
import time,json
from v20ab_sphere import Sphere
import v20ab_pp as pp
import v20ab_kernel as ker
ROOT=Path(__file__).resolve().parents[1]
C=fmpq_mpoly_ctx.get(('A','B','m','r'))
ONE=C.constant(1);ZERO=C.constant(0)
class F:
    __slots__=('n','d')
    def __init__(self,n=ZERO,d=ONE):
        if not n:self.n,self.d=ZERO,ONE;return
        if d==ONE:self.n,self.d=n,d;return
        g=n.gcd(d)
        n,d=n//g,d//g
        h=d.leading_coefficient();self.n,self.d=n/h,d/h
    @staticmethod
    @lru_cache(None)
    def make(n):
        g=Fraction(n)
        return F(C.constant(fmpq(g.numerator,g.denominator)))
    def __add__(self,b):
        if isinstance(b,K):return b+self
        if not isinstance(b,F):b=F.make(b)
        if not b.n:return self
        if not self.n:return b
        if self.d==b.d:return F(self.n+b.n,self.d)
        g=self.d.gcd(b.d)
        q=self.d//g;p=b.d//g
        return F(self.n*p+b.n*q,self.d*p)
    __radd__=__add__
    def __neg__(self):
        h=object.__new__(F)
        h.n=-self.n;h.d=self.d
        return h
    def __sub__(self,b):return self+(-b)
    def __rsub__(self,b):return -self+b
    def __mul__(self,b):
        if isinstance(b,K):return b*self
        if not isinstance(b,F):b=F.make(b)
        if not self.n or not b.n:return F()
        return F(self.n*b.n,self.d*b.d)
    __rmul__=__mul__
    def __truediv__(self,b):
        if not isinstance(b,F):b=F.make(b)
        return F(self.n*b.d,self.d*b.n)
    def __rtruediv__(self,b):return F.make(b)/self
    def __pow__(self,n):return F(self.n**n,self.d**n)
class K:
    __slots__=('d',)
    def __init__(self,data):
        self.d=data if isinstance(data,dict) else {data:F.make(1)}
    def __add__(self,b):
        if not isinstance(b,K):b=K({'const':b if isinstance(b,F) else F.make(b)})
        out=self.d.copy()
        for k,w in b.d.items():out[k]=out[k]+w if k in out else w
        return K(out)
    __radd__=__add__
    def __neg__(self):return K({k:-v for k,v in self.d.items()})
    def __sub__(self,b):return self+(-b)
    def __rsub__(self,b):return -self+b
    def __mul__(self,b):
        assert not isinstance(b,K)
        return K({k:v*b for k,v in self.d.items()})
    __rmul__=__mul__
    def __truediv__(self,b):return K({k:v/b for k,v in self.d.items()})

class Primitive(Sphere):
    def single(self,k,j):
        if j==1:
            if self.lines[k][2]:return 0
            return K(f'S{k}')
        return super().single(k,j)
    def pair(self,k,j,l,h):
        a=self.lines[k][2];b=self.lines[l][2]
        if not a and not b:
            if k>l:return self.pair(l,h,k,j)
            return K(f'J{k}{j}{l}{h}')
        if b and not a:return self.pair(l,h,k,j)
        A=self.origin[k];B=self.origin[l]
        c=A*B-self.sp(self.lines[k][1],self.lines[l][1])
        if b:return K('Z')/c
        f=K(f'L{k}{l}')
        e=self.det[l];w=c/A
        return f/(2*c) if h==1 else ((f-2)/w+2*B/e)/(2*c)
def local(f,**replace):return FunctionType(f.__code__,{**f.__globals__,**replace},f.__name__,f.__defaults__)

def fixed(pg=False):
    A,B,m,r=map(F,C.gens())
    W=1-m-A-B
    x=A+W;y=B+W
    z=W/(x*y)
    return local(pp.fixed,Sphere=Primitive)(x,y,z,r,pg,None,lambda x:0)[0]

def mixed(gluon=False):
    A,B,u,x=map(F,C.gens());S=1-u-A-B
    return local(ker.mixed,Sphere=Primitive)(S,A,B,u,x,gluon,None,None)
def pdata(p):
    return [[*map(int,v),int(c.numerator),int(c.denominator)] for v,c in p.terms()]
def store(name,Ks):
    out=[]
    for f in Ks:
        row={}
        for a,p in sorted(f.d.items()):
            if not p.n:continue
            print(name,a,len(p.n),p.d.factor(),flush=True)
            q,b=p.d.factor()
            row[a]=dict(top=pdata(p.n),scalar=str(q),factors=[(pdata(g),int(h)) for g,h in b])
        out.append(row)
    (ROOT/f'data/v20ab_reduce_{name}.json').write_text(json.dumps(out,separators=(',',':'))+'\n',encoding='utf-8')
if __name__=='__main__':
    import sys
    for s in sys.argv[1:] or ['pp','pg']:
        t=time.time()
        x=[fixed(s=='pg')] if s in ('pp','pg') else mixed(s=='g')
        store(s,x);print(s,time.time()-t,flush=True)
