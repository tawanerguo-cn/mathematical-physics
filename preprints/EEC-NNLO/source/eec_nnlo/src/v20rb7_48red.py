"""Rational contiguous shifts over the seven inner moments."""
from v20rb7_48sys import *

@lru_cache(None)
def monomial(m,n):return AP([0,1])**m*AP([1,-1])**n

class Row:
    def __init__(self,row,x=0,j=0):self.row=row;self.x=x;self.j=j
    def shift(self,x,j=0):return Row(self.row,self.x+x,self.j+j)
    def __mul__(self,v):return Row([p*v for p in self.row],self.x,self.j)
    __rmul__=__mul__
    def __neg__(self):return self*(-1)
    def __truediv__(self,v):return self*(1/v)
    def __add__(self,other):
        x=min(self.x,other.x);j=min(self.j,other.j)
        a=monomial(self.x-x,self.j-j)
        b=monomial(other.x-x,other.j-j)
        return Row([p*a+q*b for p,q in zip(self.row,other.row)],x,j)
    def __sub__(self,other):return self+(-other)
    def value(self,V):return sum(p(-1)*u for p,u in zip(self.row,V.entries()))*((-1)**self.x)*C(2)**self.j

def reduce48(P,nu,S):
    g,v,w,c,d,u,f=[Row([AP([int(i==j)])for j in range(7)])for i in range(7)]
    A,B1=differential(P,nu,S)
    @lru_cache(None)
    def endpoint(n,p):
        if n>1:
            if n==2 and not p:return d
            return (endpoint(n-1,p)-endpoint(n-1,p-1)).shift(-1)
        if p>0:
            return (u-endpoint(n,p-1)*(nu+2-P-p)).shift(0,-1)/(P+p-1)
        if p<0:
            return (u-endpoint(n,p+1).shift(0,1)*(P+p))/(nu+1-P-p)
        return c

    @lru_cache(None)
    def higher(n,p):
        if n>2:
            return (higher(n-2,p)-core(n-2,p)*(P+p+S)+endpoint(n-2,p)).shift(-1)
        if p:
            # theta lowers to two rational rows using differentiation.
            return derivative(core(n,p))+core(n,p)*(P+p)
        return derivative((g,v)[n-1])+(g,v)[n-1]*P

    def derivative(row):
        m,l=row.x,row.j
        out=[]
        t=AP([0,1]);L=AP([1,-1])
        for i,p in enumerate(row.row):
            v=(p*m+p.derivative()*t)*L-p*l*t
            for j,q in enumerate(row.row):
                v+=q*(L*A[j,i]-t*B1[j,i])
            out.append(v)
        return Row(out,m,l-1)

    @lru_cache(None)
    def core(n,p):
        assert p>=0 and n>=1
        if p:return higher(n,p-1)/(P+p-1)
        if n<4:return (g,v,w)[n-1]
        return ((higher(n,0)-higher(n-1,0))*2-core(n-1,0)*(n-1-S-2*P)
                -endpoint(n-1,0))/(2*P-n-nu)

    @lru_cache(None)
    def mixed(n,p,i,l):
        assert p>=0 and l>=0
        q=P+p
        if l:
            # IBP in u first, before integer moves of D.
            return (endpoint(n,p+i)+(mixed(n+1,p+1,i,l-1)-mixed(n+2,p+1,i,l-1)).shift(1)*q)/(S+l)
        if i<0:return mixed(n,p,i+1,0)-mixed(n+1,p,i+1,0).shift(1)
        if not i:return core(n,p)
        if i>1:
            r=i-1
            z=mixed(n,p,r,0)
            y=endpoint(n,p+r).shift(1)+mixed(n+1,p+1,r-1,0).shift(1)*(2*q)
            y-=z.shift(1)*(n+S-r)
            y+=(z-mixed(n,p,r-1,0))*(n+nu+1-2*q-r)
            return (z*r-y).shift(0,-1)/C(r)
        if n>1:return (mixed(n-1,p,1,0)-core(n-1,p)).shift(-1)
        if p:
            z=mixed(1,p-1,1,0)
            y=(z*(S+q-1)-endpoint(1,p)).shift(1)
            return ((core(1,p)+core(2,p).shift(1))*(q-1)-y).shift(0,-1)/(q-1)
        return f

    @lru_cache(None)
    def red(n,p,i,l,v):
        if v:return red(n,p,i,l,v-1)-red(n+1,p,i,l,v-1)
        return mixed(n,p,i,l)
    return red

