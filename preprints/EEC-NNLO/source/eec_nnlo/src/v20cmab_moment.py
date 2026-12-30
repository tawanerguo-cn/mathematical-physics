"""Mellin finite parts on a tensor-product Chebyshev grid with up to three logs."""
from v20cmab_geometry import *
from flint import arb,ctx
from math import comb,factorial
from collections import defaultdict
class Logs:
    __slots__=('c',)
    def __init__(self,c):self.c=c
    def __mul__(self,z):
        if not isinstance(z,Logs):return Logs({k:f*z for k,f in self.c.items()})
        a=defaultdict(int)
        for i,v in self.c.items():
            for j,w in z.c.items():a[tuple(sorted(i+j))]=a[tuple(sorted(i+j))]+v*w
        return Logs(a)
    __rmul__=__mul__
    __array_priority__=1000
    def __add__(self,t):
        a=self.c.copy()
        for k,v in (t.c.items()if isinstance(t,Logs)else[((),t)]):a[k]=a.get(k,0)+v
        return Logs(a)
    __radd__=__add__
    def __neg__(self):return self*(-1)
    def __sub__(self,t):return self+(-t)
    def __rsub__(self,t):return (-self)+t
    def __truediv__(self,t):return self*(1/t)
def log(value,rates):
    return Logs({():np.log(value),**{(i,):v for i,v in enumerate(rates)if v}})
def factor(f,rates,w):
    return Logs({():f,**{(i,):w*k for i,k in enumerate(rates)if k}})

@lru_cache(None)
def base(n,g,m,K,pole=True):
    """nu^(m+1) int x^(g nu-1) log^m x, or ordinary integral when g=0."""
    from mpmath import mp
    with mp.workdps(45+n):
        vals=np.empty((n,K+1),float)
        for i in range(n):
            u=[mp.zero]*(K+1)
            h=mp.one
            for j in range(i+1):
                if g and pole and not j:
                    u[0]+=h*(-1)**m*factorial(m)/g**(m+1)
                else:
                    r=j if (g and pole)else j+1
                    for l in range((K-m if pole else K+1) if g else 1):
                        q=l+m+1 if (g and pole)else l
                        u[q]+=h*((-1)**(m+l)*factorial(m)*comb(m+l,l)*g**l)/mp.mpf(r)**(m+1+l)
                h*=mp.mpf(-2)*(i-j)*(i+j)/((2*j+1)*(j+1))
            vals[i]=[float(v)for v in u]
    # Moment transforms can cancel heavily for positive order logs.
    theta=np.pi*(np.arange(n)+.5)/n
    V=np.cos(np.outer(theta,np.arange(n)))*2/n
    V[:,0]/=2
    return V@vals

@lru_cache(None)
def matrix(n,g,p,m,K,pole=True,cut=0):
    w=np.zeros((n,K+1))
    x=np.sin(np.pi*(np.arange(n)+.5)/(2*n))**2
    for i in range(m+1):
        k=m-i if (g and pole)else 0
        b=base(n,g,i,K,pole)
        if cut:
            C=np.cos(np.pi*(np.arange(n)[:,None]+.5)*np.arange(n-cut)/n)
            b=(2*C@C.T-1)@b/n
        w[:,k:]+=b[:,:K+1-k]*(((-np.log(x))**(m-i))*comb(m,i)*p**m)[:,None]
    if g and pole:w*=x[:,None]
    return w
def integrate(G,z,mass=None):
    """Coefficients from nu^-7 to nu^0, with analytic subtractions on each endpoint face."""
    if mass is None:mass=G.u
    q=G.d
    gam=[int(v*p)for v,p in zip(G.mass,G.power)]
    phi=np.log(mass/scaled(G.x,gam))
    out=np.zeros(8)
    cuts=getattr(G,'cuts',(0,)*q)
    poles=getattr(G,'poles',(True,)*q)
    for key,val in z.c.items():
        if np.isscalar(val)and val==0:continue
        m=tuple(key.count(j)for j in range(q))
        k=sum(1+h for h,g,p in zip(m,gam,poles)if g and p)
        W=[matrix(n,g,p,a,k,pole,cut)for n,g,p,a,pole,cut in zip(G.whole,gam,G.power,m,poles,cuts)]
        for i in getattr(G,'plus',()):
            assert not (m[i] or gam[i]),(m,gam)
            W[i]=np.zeros_like(W[i]);W[i][:,0]=matrix(G.whole[i],1,1,0,1,True,cuts[i])[:,1]
        if G.tile:
            col,indices=G.tile
            W[col]=W[col][indices]
        f=val*G.J
        # Process dimensions from right to left, summing over all jet orders.
        for j in range(k+1):
            A=[np.broadcast_to(f,G.n)]
            for w in W[::-1]:
                c=A[0]@w[:,:k-j+1]
                B=[np.asarray(c[...,i]).copy()for i in range(k-j+1)]
                for l,a in enumerate(A[1:],1):
                    c=a@w[:,:k-j-l+1]
                    for i in range(l,k-j+1):B[i]+=c[...,i-l]
                A=B
            out[7-k+j:]+=np.asarray(A)
            if j<k:f=f*phi/(j+1)
    return out
def mother(chi,n,rates,dep=10):
    """Analytic remainder of atanh(sqrt(1-chi))/sqrt(1-chi) and log lift."""
    v=np.maximum(0.,1.-chi)
    t=np.sqrt(np.maximum(v,.04))
    f=(np.log1p(t)-.5*np.log(chi))/t
    for j in range(n):f=(f-1/(2*j+1))/np.maximum(v,.04)
    mask=v<.18
    if np.any(mask):
        y=v[mask];a=0
        for j in range(22,-1,-1):a=a*y+1/(2*(n+j)+1)
        f[mask]=a
    if not any(rates):return Logs({():f})
    # Polynomial lift differs from the exact log coefficient by O(chi^(dep+1)).
    amp=2
    c=[1.]
    for j in range(dep):c.append(c[-1]*(n+.5+amp+j)/(j+1))
    s=0.
    for a in reversed(c):s=s*chi+a
    return factor(f,rates,-.5*s*v**amp)
def check():
    for n in (9,17):
        G=Grid(((0,0,0),standard(3),(1,0,0),{}),n)
        G.J=1.
        x,y,t=[v.reshape((1,)*j+(-1,)+(1,)*(2-j))for j,v in enumerate(G.x)]
        f=log(x,(1,0,0))*log(y,(0,1,0))*log(x*y,(1,1,0))*(1+3*x)/x
        out=integrate(G,f,x)
        assert np.max(abs(out[-4:]-[-2,-2,0,-12]))<1e-10,out
if __name__=='__main__':check()






