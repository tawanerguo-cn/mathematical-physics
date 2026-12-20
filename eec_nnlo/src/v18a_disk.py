"""Analytic boundary solution for the full cut angular integral of P."""
from v18a_arc import *
import numpy as np
from scipy.signal import fftconvolve
from scipy.special import spence

def closed(a,r,b,c,l,u):
    """Branch-safe principal dilogarithms. Off-circle generic labels."""
    B=(b-a)/r;G=(c-a)/r
    k=G.conjugate() if abs(G)<1 else 1/G
    def dlog(beta,x,y):
        if abs(beta)<1:return 1j*(y-x)+clog(1-beta*exp(-1j*y))-clog(1-beta*exp(-1j*x))
        return clog(1-exp(1j*y)/beta)-clog(1-exp(1j*x)/beta)
    def J(k,beta,x,y):
        if k==0:return 0.
        A=1-k*beta
        X=1-k*exp(1j*x);Y=1-k*exp(1j*y)
        if A==0:return .5*(clog(Y)**2-clog(X)**2)
        if A.real>=0:return clog(A)*dlog(beta,x,y)-spence(Y/A)+spence(X/A)
        def H(w):return clog(w)*clog(1-w/A)+spence(1-w/A)
        return H(Y)-H(X)
    ans=log(max(abs(c-a),r)**2)*dlog(B,l,u)+J(k,B,l,u)-J(k.conjugate(),0,-l,-u)
    if B:ans+=J(k.conjugate(),1/B,-l,-u)
    return ans.imag/2

def disks(z,h):
    for a,x in zip(z[2:],h,strict=True):
        if not x:continue
        d=1+abs(a)**2; A=1-d*x
        if A==0:raise ValueError("rotate pole off boundary")
        yield a/A,d*sqrt(x*(1-x))/abs(A),1 if A>0 else -1

def panels(caps,i):
    a,r,_=caps[i];p=[0,2*pi]
    for j,(b,t,_) in enumerate(caps):
        if j==i:continue
        d=abs(b-a)
        if abs(t-r)<d<t+r:
            u=acos((d*d+r*r-t*t)/(2*d*r));v=phase(b-a)
            p.extend([(v-u)%(2*pi),(v+u)%(2*pi)])
    p=sorted(p)
    for l,u in zip(p,p[1:]):
        w=a+r*exp(.5j*(l+u))
        if u>l and all(sign*(abs(w-b)-t)>0 for j,(b,t,sign)in enumerate(caps)if i!=j):
            yield l,u

def cutoff(q):
    if not q:return 1
    if q>=1:raise ValueError('direction on full circle, use a limit')
    size=max(2,int(np.ceil(log(1e-16*(1-q))/log(q))))
    if size>300000:raise ValueError('near tangency, use radial panels')
    return size

def boundary(a,r,b,c,l,u):
    # real part of d w log|w-c|^2/[2i (w-b)]
    B=(b-a)/r;G=(c-a)/r
    k=G.conjugate() if abs(G)<1 else 1/G
    p=B.conjugate() if abs(B)<1 else 1/B
    A=log(max(abs(c-a),r)**2);D=float(abs(B)<1)
    M=cutoff(abs(k));N=cutoff(abs(p))
    n=np.arange(1,M+1);m=np.arange(1,N+1)
    h=-k**n/n;f=np.r_[h[::-1].conj(),A,h]
    g=(D-.5)*p**m;q=np.r_[g[::-1].conj(),D,g]
    v=fftconvolve(f,q)
    j=np.arange(1,N+M+1)
    val=.5*(u-l)*v[M+N].real+np.real(v[M+N+1:]@((np.exp(1j*j*u)-np.exp(1j*j*l))/(1j*j)))
    err=.5*(u-l)*(2*abs(k)**(M+1)/(M+1)/(1-abs(k))/(1-abs(p))+abs(p)**(N+1)/(1-abs(p))*sum(abs(f)))
    return val,err

def disk(z,h,analytic=False):
    if max(h)>=1:return 0.,0.
    caps=list(disks(z,h));ans=err=0.
    for i,j,s in edges:
        b=z[i];c=z[j]
        if all(kind*(abs(b-a)-r)>0 for a,r,kind in caps):ans-=pi*s*log(abs(b-c)**2)
        for m,(a,r,kind) in enumerate(caps):
            for l,u in panels(caps,m):
                v,e=(closed(a,r,b,c,l,u),0) if analytic else boundary(a,r,b,c,l,u)
                ans-=s*kind*v;err+=e
    return -4/pi*ans,4/pi*err

def radial(z,h):
    caps=list(disks(z,h))
    x=[abs(b)**2 for b in z]
    for i,(a,r,_) in enumerate(caps):
        x.extend([(abs(a)+r)**2,(abs(a)-r)**2])
        for l,u in panels(caps,i):x.extend([abs(a+r*exp(1j*t))**2 for t in (l,u)])
    x=sorted(set([0.]+x))
    x=[v for i,v in enumerate(x) if i==len(x)-1 or x[i+1]-v>2e-14*max(v,1.)]
    return sum(quad(lambda R:reduced(z,R,h),l,u,epsabs=1.e-10,epsrel=1.e-10)[0]for l,u in zip(x,x[1:]))+slab(z,x[-1],1e20)*int(all(g>0 for _,_,g in caps))

def verify_disk():
    z=[.12+.3j,1.4+.6j,-.51-.2j,.65+.24j,.84-1.2j,-.8+.6j]
    out=[]
    for h in [[0]*4,[.12,.21,.33,.18],[.04,.03,.02,.01],[.25,.3,.37,.2]]:
        x,e=disk(z,h);y=radial(z,h);v=disk(z,h,True)[0]
        assert abs(x-v)<1.e-9
        print(x,y,x-y,e)
        assert abs(x-y)<1.e-8
        out.append(dict(h=h,x=x,y=y,closed=v,bound=e))
    from v17a_match import make,mp,combine
    p=np.array([[float(x) for x in (*v,e)] for v,e in make(4,[],[],mp.mpf('.001'))])
    I,G,K,L=p;m,n=combine(I,G,K)
    z=[complex(a,b)/(e-c) for a,b,c,e in [m,n,I,K,L,G]]
    for ratio in [.005,.05,.128]:
        h=[ratio/(2*q[3])for q in [I,K,L,G]]
        x,e=disk(z,h);y=radial(z,h);v=disk(z,h,True)[0]
        assert abs(x-v)<1.e-9
        print(ratio,x,y,x-y,e)
        assert abs(x-y)<1.e-8
        out.append(dict(h=h,x=x,y=y,closed=v,bound=e,physical=True,delta_over_eta=ratio))
    print("Li2 vs Fourier",max(abs(r["x"]-r["closed"])for r in out))
    return out
if __name__=='__main__':
    out=verify_disk()
    (Path(__file__).resolve().parents[1]/'results/v18a_disk.json').write_text(json.dumps(out)+'\n')
