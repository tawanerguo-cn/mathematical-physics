"""Common six angular moments plus a constant for all twenty physical A2/B2 interferences."""
from flint import fmpq_poly as Q, fmpq as F
from math import comb,factorial
from functools import lru_cache
from collections import defaultdict
import v7ward as core

class Rational:
    __slots__='n','d'
    def __init__(self,n=0,d=1):
        n,d=Q(n),Q(d)
        if not d:raise ZeroDivisionError
        g=n.gcd(d)
        mul=d.leading_coefficient()/g.leading_coefficient()
        self.n=(n//g)/mul
        self.d=(d//g)/mul
    def __add__(self,b):
        if not b:return self
        if not self:return b
        if isinstance(b,Rational):return Rational(self.n*b.d+self.d*b.n,self.d*b.d)
        return Rational(self.n+self.d*b,self.d)
    __radd__=__add__
    def __neg__(self):return Rational(-self.n,self.d)
    def __sub__(self,b):return self+(-b)
    def __rsub__(self,b):return b+(-self)
    def __mul__(self,b):
        if isinstance(b,Rational):return Rational(self.n*b.n,self.d*b.d)
        return Rational(self.n*b,self.d)
    __rmul__=__mul__
    def __truediv__(self,b):
        if isinstance(b,Rational):return Rational(self.n*b.d,self.d*b.n)
        return Rational(self.n,self.d*b)
    def __rtruediv__(self,b):return Rational(self.d*b,self.n)
    def __bool__(self):return bool(self.n)
    def __call__(self,x):return self.n(x)/self.d(x)
    def __repr__(self):return str((str(self.n),str(self.d)))
    def row(self):
        a=self.n.numer()*self.d.denom();b=self.d.numer()*self.n.denom()
        return [list(map(int,a)),list(map(int,b))]
one=Rational(1)
h=Rational([1,-1])
lam=3*h-7
c=2*h-4
@lru_cache(None)
def rf(a,j):
    if j>0:return rf(a,j-1)*(a*h+j-1)
    if j<0:return rf(a,j+1)/(a*h+j)
    return one
def plus(array,key,val):
    if not val:return
    if key in array:
        val=array[key]+val
        if not val:del array[key];return
    array[key]=val

def raw_slot(slot):return {(0,0,slot):one}
def collect(*args):
    # tuple of (dictionary, coefficient, shift X,shift Y)
    out={}
    for row,k,i,j in args:
        for (x,y,f),v in row.items():plus(out,(x+i,y+j,f),v*k)
    return out

@lru_cache(None)
def power(block,n):
    # Integral of s^n times reference angular kernel, and its three simple-pole insertions.
    rho=[-h+(lam if not block else 0),-h,Rational(-1)]
    mu=c if block else one
    den=mu+sum(rho)
    source=power(0,n)[0] if block else {}
    if not n:
        val,fx,fy=[raw_slot(3*block+i) for i in range(3)]
        f0=collect((val,den/rho[0],0,0),(fx,-rho[1]/rho[0],0,0),
                   (fy,-rho[2]/rho[0],0,0),(source,-one/rho[0],0,0))
        return val,f0,fx,fy
    prev=power(block,n-1)
    poles=[collect((prev[i+1],one,-int(i==1),-int(i==2)),
                   (prev[0],-one,-int(i==1),-int(i==2))) for i in range(3)]
    val=collect((source,one/(n+den),0,0),*((row,r/(n+den),0,0) for row,r in zip(poles,rho)))
    return val,*poles

@lru_cache(None)
def weight(shift,level):
    # W_(c+shift,lam+level). shift=-1 denotes W0, the pure source.
    assert shift>=-1 and level>=0
    if shift==-1:
        return {(0,j):one*((-1)**j*comb(level,j)) for j in range(level+1)}
    if level:
        den=lam+level+1-c-shift
        out={k:v*(lam+level)/den for k,v in weight(shift,level-1).items()}
        for key,v in weight(-1,level).items():plus(out,key,-v/den)
        return out
    if shift:
        cp=c+shift-1
        out={(i,n+1):v*(cp-lam-1)/cp for (i,n),v in weight(shift-1,0).items()}
        for key,v in weight(-1,1).items():plus(out,key,v/cp)
        return out
    return {(1,0):one}

@lru_cache(None)
def radial(delta,j,g):
    out={}
    if j>0:
        return collect(*((radial(delta,0,g+k),one*((-1)**k*comb(j,k)),0,0)
                         for k in range(j+1)))
    k=-j
    pref=rf(2,-delta)*rf(1,g)/rf(3,g-delta-1-k)
    if delta:pref=pref*(2*h-1)/(h-1)
    polys=[(0,0,0,1),(1,0,0,-1),(1,1,0,-1),(2,1,0,1)] if delta else [(0,0,0,1),(1,0,1,-1)]
    # delta=1 has (1-s)(1-Xs) relative to the reference, delta=0 has 1-Ys.
    for l in (range(1,k+1) if k else [0]):
        d=4-delta-l if k else -1
        coeff=pref*((-1)**(k-l))/(factorial(k-l)*factorial(l-1) if k else 1)
        w=weight(d,5+g-delta-k)
        for (block,n),v in w.items():
            for dn,dx,dy,f in polys:
                val=coeff*v*f
                for (x,y,i),u in power(block,n+dn)[0].items():
                    plus(out,(x+dx+y+dy,-y-dy,i),u*val)
    return out

@lru_cache(None)
def V(delta,j,q,g):
    # alpha,X,zw,1-zw,1-zw alpha,slot
    if not q:return {(0,x,0,0,b,i):v for (x,b,i),v in radial(delta,j,g).items()}
    out={}
    for k in (0,1):
        for (a,x,z,t,b,i),v in V(delta,j-1+k,q-1,g).items():
            plus(out,(a-1,x+k,z,t,b,i),v*(-1 if k else 1))
    pref=rf(2,j-1-delta)*rf(1,g)/rf(3,j-1-delta+g)
    if delta:pref=pref*(2*h-1)/(h-1)
    pref=pref*rf(1,q-1)*rf(2,-delta)/rf(2,q-1-delta)
    for l in range(q if delta else 1):
        val=pref*((-1)**(l+1)*comb(q-1,l)*factorial(l))/rf(1,l)
        plus(out,(-1,0,0,l,-l,6),val)
    return out

@lru_cache(None)
def reduce_angle(j,p,q,g):
    if p==0:return V(1,j,q,g)
    out={}
    for k in range((p-1)//2+1):
        d=p-1-2*k
        val=one*(comb(p-1,2*k)*factorial(2*k))/(rf(1,k)*factorial(k))
        for i in range(k+1):
            for l in range(d+1):
                for f in range(l+1):
                    cf=val*(comb(k,i)*comb(d,l)*comb(l,f)*(-1)**i*(-2)**f)
                    a0=k+d-l+f
                    for (a,x,z,t,b,r),v in V(0,j-1,q+k+i+l,g).items():
                        plus(out,(a,x+a0,z+a0,t+k,b-k-a0,r),cf*v)
    return out

def channel(i,j):
    tab,d=core.rows(i,j)
    out={};support=set()
    n=d.count(29 if i==1 else 30)
    D=d.count(30 if i==1 else 29)+1
    for (a,b,c0,M,t,p,q,g),num,den in tab:
        if i==4:a,b,p,q=b,a,q,p
        a-=1
        support.add((t,p,q,g))
        coeff=Rational(num,den)
        for (da,dx,dp,dt,db,s),val in reduce_angle(t,p,q,g).items():
            P=b+c0+1+da;Q0=-1+M+dx;U=b+c0+M-D+1+dp
            W=a+c0;T=-1-a-b-c0-M+D+dt
            plus(out,(P,Q0,U,W,T,-n,a+db,c0+dp,b+M-D,s),coeff*val)
    return len(tab),support,out

def all_channels():
    allrows={};count=0;angles=set()
    for i,j in core.old.residual()[6:]:
        n,s,t=channel(i,j)
        count+=n
        angles.update(s)
        allrows[i,j]=t
    return allrows,count,angles

if __name__=='__main__':
    out,n,s=all_channels()
    print('directions',n,'angular moments',len(s),'rows',sum(map(len,out.values())))
    keys=set(k for r in out.values() for k in r)
    print(len(keys),[sorted(set(k[i] for k in keys)) for i in range(10)])
    print('common exponents',len(set(k[:7] for k in keys)))
    print(power.cache_info(),radial.cache_info())
