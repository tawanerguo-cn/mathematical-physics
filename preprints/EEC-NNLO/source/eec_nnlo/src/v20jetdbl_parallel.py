"""Finite numerical check of the sole parallel scalar after exact pole extraction."""
from pathlib import Path
import time,json
import numpy as np
from scipy.special import gamma,beta,hyp2f1,roots_legendre
results=Path(__file__).resolve().parents[1]/'results'

def gl(n,p=1,mirror=False):
    z,w=roots_legendre(n)
    v=(1+z)*.5
    if mirror:
        v=v*v*(3-2*v)
        w=w*(1.5*(1-z*z))
    return v**p,w*p*v**(p-1)/2

def direct(b,n=15,alt=False):
    # x=1/lambda, H=1-G. By the leaf symmetry the domain Q<=P<=1/Q occurs twice.
    s=3+8*b
    pref=8*np.exp(-3*np.euler_gamma*b)*gamma(3-2*b)*gamma(1+b)*beta(2+4*b,3+2*b)/((1+b)*gamma(1+2*b))
    def average(H,B,D,k):
        l=B+D*k;r=l+D*H
        if b==0:return .5*(l**(-s)+r**(-s))
        return l**(b-s)*r**(-b)*hyp2f1(2*b-s,b,2*b,(D*H)/r)
    def angular(H,B,D):
        q=(average(H,B,D,0)-average(H,B,D,1-H))/(D*s)
        return np.where(D<1.e-7*B,(1-H)*(B+D*.5)**(-s),q)
    q,wq=gl(n,4 if alt else 3)
    p,wp=gl(n)
    c,wc=gl(n,2,True)
    h,wh=gl(n,1,True)
    p=p[:,None,None];wp=wp[:,None,None]
    c=c[None,:,None];wc=wc[None,:,None]
    h=h[None,None,:];wh=wh[None,None,:]
    vals=[]
    for Q,W in zip(q,wq):
        P=Q**(1-2*p)
        Wp=-2*P*np.log(Q)*wp*(1+Q)**(-1+2*b)*(1+P)**(-1+2*b)
        eta=P*Q
        D=c*(P-Q);B=1+c*Q
        A=c*(1-eta)/(1-c*eta)
        Wc=wc*c**(1+2*b)*(1-c)**(4+6*b)*(1-c*eta)**(-2*b)
        def F(t):
            return hyp2f1(3-2*b,2+4*b,5+6*b,np.minimum(1-1.e-16,1-c*(1-t)/(1-A*t)))*(1-A*t)**(-1-b)*angular(t,B,D)
        F0=F(0)
        V=F0 if b==0 else F0+np.sum(2*b*wh*h**(2*b-1)*(F(h)-F0),axis=2,keepdims=True)
        vals.append(W*np.sum((Wp*Wc)*V))
    res=float(pref*2*sum(vals))
    if not np.isfinite(res):raise ArithmeticError('Use v20jetdbl_quad.py for high orders')
    return res

def check(n,d=.006,K=4,alt=False):
    start=time.perf_counter()
    v={j:direct(j*d,n,alt)for j in range(-K,K+1)}
    # Symmetric stencil through degree 2K.
    x=np.arange(-K,K+1,dtype=float)
    c=np.polynomial.polynomial.polyfit(x,list(v.values()),2*K)
    vals=[float(q/d**i)for i,q in enumerate(c[:4])]
    print('parallel',n,d,K,alt,vals,round(time.perf_counter()-start,2),flush=True)
    return dict(n=n,d=d,K=K,alt=alt,stencil=v,values=vals)
if __name__=='__main__':
    import sys
    U=[]
    for n in map(int,sys.argv[1:]):
        U.append(check(n))
        # Direct finite differences are a small-order diagnostic only.
