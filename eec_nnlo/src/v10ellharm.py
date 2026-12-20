"""Tensor harmonic reduction of the full crossed RRg numerator E=(5,10,20,24,29,30)."""
from v10ell import root,json,np
from scipy.special import loggamma,digamma,roots_legendre
from scipy.special import comb as binom
from math import comb
from fractions import Fraction
from functools import lru_cache
from time import time
@lru_cache(None)
def basis():
    tab=json.loads((root/'results/v10ell.json').read_text())
    assert not tab['FFF'] and {tuple(p):-Fraction(w)/2 for p,w in tab['FFA']}=={tuple(p):Fraction(w) for p,w in tab['FAA']}
    x=tab['FFA']
    def group(i,j):
        return sorted(set(tuple(p[i:j]) for p,w in x))
    outer=group(0,4);rad=group(4,6);ang=group(6,10);ra=group(4,10)
    d=np.zeros((4,len(outer),len(ra)))
    for p,w in x:
        d[p[10],outer.index(tuple(p[:4])),ra.index(tuple(p[4:10]))]=float(Fraction(w))
    return outer,rad,ang,ra,d
def beta(a,b):return np.exp(loggamma(a)+loggamma(b)-loggamma(a+b))
def quad(N):
    x,w=roots_legendre(N)
    # Smooth endpoint logs at both ends.
    t=(x+1)/2
    a=t**3;b=(1-t)**3
    return np.minimum(a/(a+b),1.-1.11e-16),w*1.5*(t*(1-t)/(a+b))**2
def gauss(a,b,x):
    # B(a,b) 2F1(a,b;a+b;1-x) plus log x minus k
    k=2*digamma(1.)-digamma(a)-digamma(b)
    lo=x<.45;hi=~lo
    t=x[lo];s=1-x[hi]
    u=np.ones_like(t);v=np.ones_like(s)
    z=np.ones_like(s,dtype=complex)
    y=np.zeros_like(t,dtype=complex)
    L=k-np.log(t)
    for n in range(1,93):
        c=(a+n-1)*(b+n-1)/n
        u=u*(t*c/n)
        L=L+2/n-1/(a+n-1)-1/(b+n-1)
        y+=u*L
        v=v*(s*c/(a+b+n-1))
        z+=v
    out=np.empty(len(x),dtype=complex)
    out[lo]=y;out[hi]=z*beta(a,b)+np.log(x[hi])-k
    return out,k
def gegen(t,d,n):
    u=np.ones((n+1,len(t)),complex)
    u[1]=t
    for l in range(1,n):
        s=l/(l+1+2*d)
        u[l+1]=(1+s)*t*u[l]-s*u[l-1]
    return u
def radial(d,n,N):
    h=1+d
    x,w=quad(N)
    G=gegen(1-2*x,d,n)
    i=np.arange(1,n+1)
    f=np.r_[1,np.cumprod(i/(i+2*d))]
    q=digamma(1+2*d)-digamma(d)+np.r_[0,np.cumsum(1/i+1/(i+2*d))]
    l=np.arange(n+1)
    dim=(2*l+1+2*d)/(1+2*d)/f
    norm=dim*(-1)**l*d*d
    p=w*np.exp(d*np.log(x*(1-x)))/x/beta(h,h)
    ret=[]
    for a,b in basis()[1]:
        z,k=gauss(a+2*d,b+2*d,x)
        ret.append(norm*(G@(p*z)+(q+k)*(1+2*d)*f/d))
    return np.stack(ret)
def weights(d,n,t):
    # solid Q_l(i+p j, j+q i), differentiated with normalized binomials
    nt=len(t)
    orders=[(l-k,k) for l in range(5) for k in range(l+1)]
    G=np.zeros((n+1,15,nt),complex)
    G[0,0]=1.
    P={(0,0):t,(1,0):1,(0,1):1,(1,1):t}
    R={(i,j):u*v for i,u in enumerate([1,2*t,1]) for j,v in enumerate([1,2*t,1])}
    for l in range(n):
        s=l/(l+1+2*d)
        for L,poly,b in [(l,P,1+s),(l-1,R,-s)]:
            if L<0:continue
            for (j,k),val in poly.items():
                dest=[];src=[]
                for a,c in orders:
                    if a+j+c+k>4:continue
                    src.append(orders.index((a,c)));dest.append(orders.index((a+j,c+k)))
                G[l+1,dest]+=b*val*G[L,src]
    ell=np.arange(n+1)
    for i,(p,q) in enumerate(orders):
        G[:,i]/=np.maximum(1,binom(ell,p)*binom(ell,q))[:,None]
    return {u:G[:,i] for i,u in enumerate(orders)}
def harmonics(d,n,t):
    m=3+2*d
    G=weights(d,n,t)
    l=np.arange(n+4)
    c=np.zeros((3,4,n+4),complex)
    c[0,0]=(1+2*d)*np.r_[1,np.cumprod(l[1:]/(l[1:]+2*d))]
    c[1,0,0]=d;c[2,0,:2]=d*np.array([.5,-.5/m])
    for p in range(1,4):
        j=l[2*p:]
        c[:,p,j]=(j*(j-1)*c[:,p-1,j-2]-(j-2*p+2)*(j-2*p+1)*c[:,p-1,j])/(2*p*(m+2*j-2*p-2))
    l=l[:n+1]
    @lru_cache(None)
    def coef(i,j):
        out=np.zeros((j+1,len(l),len(t)),complex)
        for k in range(j+1):
            for r in range(k,j+1):
                for p in range(k,(r+k)//2+1):
                    v=r-2*p+k
                    f=(-1)**r*comb(j,r)*comb(p,k)*2.**(k-j)*c[i,p,l+r]*binom(l+r-2*p,v)/binom(l+r,r)
                    out[k]+=f[:,None]*t**v
        return out
    w={}
    for i,j,p,q in basis()[2]:
        f=coef(i,q);g=coef(j,p)
        v=sum(f[r]*g[s]*G[r,s] for r in range(q+1) for s in range(p+1))
        w[i,j,p,q]=v
    return w
def angular(d,n,nt,t,window=None):
    # d^4 times full spectator kernel. Use a high-order Cesaro/Euler taper.
    rad=radial(d,n,nt)
    ang=harmonics(d,n,t)
    _,r,_,ra,dic=basis()
    cut=n//4
    weight=np.r_[np.ones(cut),np.cumsum(binom(n-cut,np.arange(n-cut+1)))[::-1]/2.**(n-cut)]
    if window is not None: weight=window
    a=np.stack([(rad[r.index(v[:2])]*weight)@ang[v[2:]] for v in ra])
    b=np.polynomial.polynomial.polyval(d,dic)
    return b@a
def runpoint():
    for d in [.45,1.5,.025]:
        for n in [24,64,128,220]:
            val=angular(d,n,3*n+64,np.array([.74,.12,-.34]))
            print(d,n,np.round(val.sum(axis=0),8),flush=True)
if __name__=='__main__':runpoint()
