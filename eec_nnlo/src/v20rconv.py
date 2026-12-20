"""Certified local Mellin expansion and uniform polynomial coefficient bounds.
An input B is a v20horn.Block after the monomial minima have been extracted.
All functions operate on one source partition and one cone at a time.
"""
from fractions import Fraction as Fr
from math import prod,ceil,comb,factorial,lcm
from flint import arb,fmpq as Q,fmpq_poly as Poly
from v20horn import majorant

def norm(B,r):
    """Upper bound of G_k(b) * B.factor including the constant angle (if requested below)."""
    R=arb(r); j=3 if B.cut=='UV' else 4
    def lg(a):
        return 2*(a*R)**2/(1-a*R)
    g=(lg(1)+lg(2)+lg(j)).exp()*2*(1+2*R)/((1-j*R)*(2-j*R))
    g*=(arb.pi()*R).exp() if B.cut=='RV' else arb('0.5')
    return g*sum(abs(arb(w))*R**i for i,w in enumerate(B.factor.coeffs()))

def bounds(lo,hi,p,e,phase=False):
    """sup |P^(-p-sb)| on lo <= |P| <= hi, |s b| <= e."""
    l=arb(lo);h=arb(hi);a=arb(e)
    return (l**(-p) if p>=0 else h**(-p))*(h.max(1/l)**a)*((arb.pi()*a/2).exp() if phase else 1)

def inflate(P,cap):
    """P(1+h,...,1+h), truncated at h^cap, also valid for signed majorants."""
    u=[Q(0)]*(cap+1)
    for m,c in P.items():
        k=sum(m)
        for j in range(min(cap,k)+1):u[j]+=abs(c)*comb(k,j)
    return Poly(u)

def fixed_shift(a,s,r,rad=Q(1)):
    """Integration by parts of a single b-dependent endpoint, with derivatives measured in factorial units."""
    m=max(0,1-a)
    u=Q(1);v=Q(0)
    for j in range(m):
        e=abs(a+j)-abs(s)*r if a+j else abs(s)*r
        if not e>0:raise ArithmeticError(('unshifted endpoint',a,s,j))
        v+=u/e
        u*=Q(j+1)/(e*rad)
    return v+u/(a+m-abs(s)*r)

class Germ:
    """Positive Mellin cone, including its explicit inverse Beta kernel."""
    def __init__(self,B,w,r=None):
        if min(w)<0 or not any(w):raise ValueError('A positive cone is required.')
        self.B=B;self.w=tuple(w)
        self.L=L=lcm(*(t for t in w if t))
        self.r=r or Q(1,4*L*max(4,*map(abs,B.slope)))
        assert self.r<=Q(1,4*L*max(4,*map(abs,B.slope)))
        self.delta=Q(1,4*L)
        pol=[inflate(p,max(map(sum,p)))for p in B.P]
        radii=[]
        null=(0,)*B.dim
        # Every unit has a complex neighbourhood of the whole real cube.
        for p,z in zip(B.P,pol):
            u=Q(1)
            while 2*(z(u)-z[0])>p[null]:u/=2
            radii.append(u)
        self.rad=rad=min(radii)
        self.radius=rad**sum(w)
        C=norm(B,self.r)
        for p,z,a,d in zip(B.P,pol,B.power,B.rate):
            err=z(rad)-z[0]
            C*=bounds(p[null]-err,z(rad),a,abs(d)*self.r,True)
        for p in B.numer:C*=arb(inflate(p,max(map(sum,p)))(rad))
        for a,s,i in zip(B.a,B.slope,w):
            if not i:C*=arb(fixed_shift(a,s,self.r,rad))
        self.C=C

    def line(self,N):
        """Bound on Re(lambda) = (N+1/2)/L. No B(lambda,J) factor."""
        if N<0:raise ValueError(N)
        h=Q(2*N+1,2*self.L)
        C=self.C
        for a,s,w in zip(self.B.a,self.B.slope,self.w):
            if not w:continue
            m=max(0,ceil(Fr(str(h*w-a))))
            u=Q(1);v=Q(0)
            for j in range(m):
                e=h*w-a-j-abs(s)*self.r
                assert e>=self.delta
                v+=u/e;u*=Q(j+1)/(e*self.rad)
            C*=arb(v+u/(a+m-h*w-abs(s)*self.r))
        return h,C

    def tail(self,N,x,k=0,angle=True):
        """Bound on the exact right-line remainder for x=z/(1-z)>0.
        angle=True includes [z(1-z)]^b z^(-eta); False omits that prefactor.
        Both include G and the Beta(lambda,J) kernel.
        """
        x=arb(x)
        if not(0<x and x<1):raise ValueError('require 0 < x < 1')
        h,C=self.line(N)
        R=arb(self.r);j=3 if self.B.cut=='UV'else 4
        beta=(2+j*R)*(1+j*R)/(1-j*R)
        A=C*beta*x**arb(h)/(2*arb(h))*R**(-k)
        if angle:A*=((1+x)/x)**3*x**(-R)
        return A

    def cell(self,n,x,k=0):
        """Bound [b^k] of one lattice bin in x^eta (1+x)^(-J) G Q.
        The bin surrounds all poles with b-independent part n/L.
        The formula bounds the contribution on the positive real interval.
        """
        if n<0:raise ValueError(n)
        X=arb(x)
        if not(0<X and X<1):raise ValueError('require 0 < x < 1')
        h=Q(2*n+1,2*self.L)
        A=self.C
        for a,s,w in zip(self.B.a,self.B.slope,self.w):
            if not w:continue
            m=max(0,ceil(Fr(str(h*w-a))))
            A*=arb(Q(2)*(m+1)**2/self.delta**3/self.rad**m)
        return A*X**arb(h-Q(1,self.L))*arb(self.r)**(-k)*2/(arb.pi()*self.L)
    def local_tail(self,N,x,k=0):
        """Sum of cell majorants in x^eta (1+x)^(-J) G Q beyond bin N."""
        X=arb(x)
        n=N+1
        # Use an affine polynomial envelope, avoiding oscillatory ceilings.
        C=self.C*2/(arb.pi()*self.L)*arb(self.r)**(-k)*X**arb(Q(-1,2*self.L))
        ratio=(X/arb(self.radius))**arb(Q(1,self.L))
        first=C*ratio**n
        for a,w in zip(self.B.a,self.w):
            if not w:continue
            m=Q((2*n+1)*w,2*self.L)+max(0,-a)+2
            first*=arb(2*m*m/self.delta**3)*arb(self.rad)**arb(-Q(w,2*self.L)-max(0,-a)-1)
            ratio*=arb(1+Q(w,self.L)/m)**2
        return first/(1-ratio) if ratio<1 else arb('+inf')

    def angle_ring(self,N,x0,d,k=0):
        """Supremum of [b^k] E remainder on |w|=d, r=x0*((1+w)/(1-w))^2."""
        if not (0<d<1 and N>=0):raise ValueError((d,N))
        t=arb(x0);y=arb(d)
        lo=t*((1-y)/(1+y))**2
        hi=t*((1+y)/(1-y))**2
        if not (lo>0 and hi<arb(self.radius)):raise ValueError((lo,hi,self.radius))
        R=arb(self.r)
        return (self.local_tail(N,hi,k)*arb(2*self.L)/(2*N+1)
                *((1+hi)/lo)**3*lo**(-R)*(arb.pi()*(R+arb(1)/(2*self.L))).exp())

