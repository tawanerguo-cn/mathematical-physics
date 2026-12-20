"""Polynomial EEC, n=4,5. Exact at any rational D>3.
dPi_n=(2*pi/Phi2)^(n-2) dPhi_n/Phi2. Absolute Q=1.
The measured unordered pair includes both directions. No spin or coupling factors.
"""
from phase_mom3 import F,mp,ROOT,comb,factorial,lru_cache,mid,out,Gram,split,ctx,rat,dump,read
from math import prod
from collections import defaultdict
from itertools import combinations
@lru_cache(None)
def rise(a,j):
    return prod((a+k for k in range(j)),start=F(1))
def Bshift(a,i,b,j):
    return rise(a,i)*rise(b,j)/rise(a+b,i+j)
class Projection:
    def __init__(self,D,n=5):
        self.d=F(D);self.n=n
        self.h=(self.d-2)/2
        if n not in (4,5) or self.d<=3:raise ValueError('n=4,5 and rational D>3')
        self.u=2*self.h+1;self.m=(n-3)*self.h
        self._cache={};self._beam={}
    def omega(self,p):
        if p in self._cache:return self._cache[p]
        n=sum(p)
        if n==0:return mid.constant(1)
        if n%2:return mid.constant(0)
        i=next(i for i in range(3) if p[i])
        a=list(p);a[i]-=1
        v=mid.constant(0)
        for j in range(3):
            if a[j]:
                b=a.copy();b[j]-=1
                v+=Gram[i][j]*a[j]*self.omega(tuple(b))
        self._cache[p]=v/(self.d+n-3)
        return self._cache[p]
    def beam(self,x,y):
        if (x,y) not in self._beam:
            self._beam[x,y]=tuple((-1)**k*comb(x,k)*comb(y,k)*factorial(k)*rise(self.h,x+y-k)/rise(2*self.h,x+y)
                for k in range(min(x,y)+1))
        return self._beam[x,y]
    def stage(self,q):
        t=mid.constant(0)
        for start in range(0,len(q),60000):
            pieces={}
            for i in range(start,min(start+60000,len(q))):
                e=q.monomial(i)
                if sum(e[7:])%2:continue
                pieces.setdefault(e[7:],{})[e[:7]]=q.coefficient(i)
            for h,v in pieces.items():t+=mid.from_dict(v)*self.omega(h)
        return t
    def reduce(self,P,i,j,spectator=None):
        r=split(P,self.n,i,j,spectator,self.stage)
        if self.n==4:return out.from_dict({key[:4]:v for key,v in r.to_dict().items() if not any(key[4:])})
        v=defaultdict(F)
        for (g,a,b,m,t,x,y),c in r.to_dict().items():
            q=c*rise(2*self.h,t+x+y)/rise(3*self.h,t+x+y)
            for k,w in enumerate(self.beam(x,y)):
                v[g+k,a+x-k,b+y-k,m+t+k]+=q*w
        return out.from_dict(dict(v))
    def transform(self,poly):
        weights=defaultdict(F)
        for (g,a,b,m),c in poly.to_dict().items():
            if a>b:a,b=b,a
            l=g+a
            for k in range(a+1):
                j=g+b+m+k
                w=c*comb(a,k)*Bshift(self.u,g+b,self.m,m+k)*Bshift(self.u,l,self.u+self.m,j)
                for t in range(a-k+1):
                    weights[int(g+k+t),int(l),int(l+j)]+=w*comb(a-k,t)*(-1)**t
        return {k:v for k,v in weights.items() if v}
    def pair(self,P,i,j,spectator=None):return self.transform(self.reduce(P,i,j,spectator))
    def sum(self,P):
        x=out.constant(0)
        for i,j in combinations(range(self.n),2):x+=self.reduce(P,i,j)
        return self.transform(x)
    def factor(self,z):
        z=mp.mpf(z);h=rat(self.h);u=rat(self.u);m=rat(self.m)
        return ((z*(1-z))**(h-1)/mp.beta(h,h)*mp.beta(2*h,h)**(self.n-4)
            *mp.beta(u,m)*mp.beta(u,u+m)/2)
    def value(self,rows,z):
        z=mp.mpf(z)
        if not 0<z<1:raise ValueError('strict interior required')
        u=rat(self.u);m=rat(self.m)
        vals=defaultdict(lambda:mp.zero)
        for (e,l,r),q in rows.items():vals[l,r]+=rat(q)*z**e
        return self.factor(z)*mp.fsum(c*mp.hyp2f1(u+l,u+l,2*u+m+r,z)
                       for (l,r),c in vals.items())
    def norm(self):
        # Relative to four-dimensional couplings and Born spin denominator 4.
        eps=1-rat(self.h)
        return (mp.exp(mp.euler*eps)*mp.gamma(1-eps)/mp.gamma(2-2*eps))**(self.n-2)/(1-eps)
    def volume(self):
        return mp.fprod(mp.beta(2*rat(self.h),j*rat(self.h)) for j in range(1,self.n-1))
    def inclusive(self,P,i=0,j=1):
        # Two successive energy fractions x,w and relative angle c in the first recoil rest frame.
        # g=x*w*c, A=x*(1-w*c), B=w*(1-x), m=(1-x)*(1-w).
        # Output is normalized to unit unmeasured phase volume.
        h=self.h; n=self.n
        v=F(0)
        for (g,a,b,m),q in self.reduce(P,i,j).to_dict().items():
            for l in range(a+1):
                v+=q*(-1)**l*comb(a,l)*Bshift(2*h,g+a,(n-2)*h,b+m)*Bshift(2*h,g+b+l,(n-3)*h,m)*Bshift(h,g+l,h,0)
        return v
