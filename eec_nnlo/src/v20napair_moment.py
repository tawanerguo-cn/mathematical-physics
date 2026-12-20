"""Four-variable representation of Qpair: conditional daughter moments by local series.

No tree, spin, angular or measurement routines are shared with v20napair.cpp.
Inputs q_i are the four unsplit triangle weights, up to a common factor.
"""
import math
from functools import lru_cache
import numpy as np
from numpy.polynomial import Polynomial as Poly
from scipy.special import expn
import mpmath as mp

RADIUS=1.5

def _forms(q,p):
    q=np.asarray(q,dtype=float)
    if q.shape!=(4,) or not np.all(q>=0) or not q[3]>0 or p not in (0,1,3):
        raise ValueError('q0,q1,q2>=0, q3>0, p=0,1,3')
    q=q/q.max()
    # Square roots of all nonzero candidate weights. A candidate also carries
    # its coefficient in the numerator of the daughter-symmetric partition.
    for i,w in enumerate(q):
        if not w:continue
        if i==p:yield math.sqrt(w),0.,float(i==3)
        else:
            yield 0.,math.sqrt(w),.5*float(i==3)
            yield math.sqrt(w),-math.sqrt(w),.5*float(i==3)

def breaks(forms):
    x={0.,.5}
    for a,b,_ in forms:
        for c,d,_ in forms:
            for r in (1.,math.sqrt(2.)):
                if b!=r*d:
                    t=(r*c-a)/(b-r*d)
                    if 0<t<.5:x.add(t)
    # Coalesce numerically identical crossings from different candidate pairs.
    out=[0.]
    for t in sorted(x):
        if t-out[-1]>32*math.ulp(t):out.append(t)
    out[-1]=.5
    # A crossing matters only when it changes the upper envelope or an active gate.
    last=None;chosen=[]
    for l,r in zip(out,out[1:]):
        t=(l+r)/2
        w=[(a+b*t)**2 for a,b,_ in forms]
        j=max(range(len(w)),key=w.__getitem__)
        mask=(j,tuple(2*z>w[j] for z in w))
        if mask!=last:chosen.append(l)
        last=mask
    return chosen+[.5]

def _chart(forms,l,r):
    # Scale by the branch midpoint, group denominators using either x^6, y^6 or 1.
    center=(l+r)/2 if l else 0.;rad=(r-l)/2 if l else r
    x=Poly([center,rad]);mid=(l+r)/2
    a,b,_=max(forms,key=lambda u:u[0]+mid*u[1])
    high=(a+b*mid)**2
    factors={};terms=[]
    for c,d,h in forms:
        q=(c+mid*d)**2
        if high>=2*q:continue
        if c==a and d==b:terms.append((None,h,Poly([1.])));continue
        key=1 if d>0 else -1 if d<0 else 0
        u=(c+x*d)**2/q
        m=(a+x*b)**2/q
        if key:factors[key]=u**3
        terms.append((key,h,(2*u-m)**2*(2*m-u)))
    num=Poly([0.]);den=Poly([0.])
    for key,h,p in terms:
        for k,f in factors.items():
            if k!=key:p=p*f
        num=num+h*p;den=den+p
    return center,rad,num,den

def _arcs(forms,l,r,depth=0):
    if depth>70 or (l+r)/2 in (l,r):raise ArithmeticError('unresolved partition boundary')
    c,d,P,Q=_chart(forms,l,r)
    if not any(P.coef):return
    R=RADIUS
    low=abs(Q.coef[0])-np.polynomial.polynomial.polyval(R,np.r_[0.,abs(Q.coef[1:])])
    if low>.15*abs(Q.coef[0]) and (c==0 or c>R*d) and 1-c>R*d:
        yield c,d,P,Q,np.polynomial.polynomial.polyval(R,abs(P.coef))/low
    else:
        mid=(l+r)/2
        yield from _arcs(forms,l,mid,depth+1)
        yield from _arcs(forms,mid,r,depth+1)

@lru_cache(96)
def _cached_arcs(q,p):
    f=list(_forms(q,p))
    b=breaks(f)
    ans=[]
    for l,r in zip(b,b[1:]):
        ans.extend(_arcs(f,l,r))
    return ans

def arcs(q,p):
    return iter(_cached_arcs(tuple(q),p))

def _endpoint(n,a):
    # J[j]=E_{j+2}(a), K[j]=int_0^1 w^j log(w) exp(-a/w) dw.
    # Differentiate once at the stable pivot and recurse away from it.
    if a==0:
        v=1/np.arange(1,n+1,dtype=float)
        return v,-v*v
    if a>745:return np.zeros(n),np.zeros(n)
    J=expn(np.arange(2,n+2),a)
    j=min(n-1,max(0,int(a)-1))
    K=np.empty(n)
    with mp.workdps(28):
        K[j]=float(mp.diff(lambda t:mp.expint(t,a),j+2))
    for i in range(j+1,n):K[i]=(-J[i]-a*K[i-1])/(i+1)
    for i in range(j,0,-1):K[i-1]=(-J[i]-(i+1)*K[i])/a
    return J,K

def moment(q,p,A=0.,B=0.,n=96):
    """Return (I0,I1), a real-arithmetic truncation majorant and the arc count.

    I0=2 int_0^(1/2) rho_bar(x) exp(-A/x-B/y) (1-2xy) dx
    I1 replaces (1-2xy) with 2xy+2(1-2xy)log(xy).
    The analytic majorant excludes roundoff and is evaluated in floating point.
    """
    if A<0 or B<0 or n<2:raise ValueError((A,B,n))
    R=RADIUS
    k=np.arange(n);circle=np.exp(2j*np.pi*k/n)
    ans=np.zeros(2);err=np.zeros(2);count=0
    bound=2*R**(-n)/(1-1/R)
    for c,d,P,Q,v in arcs(q,p):
        count+=1
        x=c+d*circle;y=1-x;X=x*y
        e=np.exp((-A/x if c else 0)-B/y)
        rho=P(circle)/Q(circle)
        fac=2*d*rho*e
        F=fac*(1-2*X)
        L=np.log(y)+(np.log(x) if c else 0)
        G=fac*(2*X+2*(1-2*X)*L)
        f,g=(np.fft.fft(np.stack([F,G]))/n).real
        xmax=(c+R*d)*(1-c+R*d)
        h=2*d*v
        fmax=h*(1+2*xmax)
        Lmax=-math.log(1-c-R*d)-(math.log(c-R*d) if c else 0)
        gmax=h*2*xmax+2*Lmax*fmax
        if c:
            J=(1+(-1.)**k)/(k+1)
            ans+=[f@J,g@J]
            err+=2*bound*np.array([fmax,gmax])
        else:
            J,K=_endpoint(n,A/d)
            ans+=[f@J,g@J+2*(f@(K+math.log(d)*J))]
            err+=bound*np.array([fmax,gmax+2*(1-math.log(d))*fmax])
    return ans,err,count
