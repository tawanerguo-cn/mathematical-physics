"""Direct checks of all primitive alpha and angular moments in the i1 reduction."""
import math
from scipy.special import roots_jacobi,hyp2f1
from scipy.integrate import quad
import numpy as np
import json
from v20jric import *

def ratval(v,x):
    if not isinstance(v,R):return float(v)
    return float(v.u(x)/v.v(x))
def checkalpha(nu,eta,A,g,bp,t,u):
    r=t*(1-u)/(1-t*u);eps=float(bp)
    a,i,k=nu
    # Feynman coordinates a0, lambda=a2/(a2+a3). a0 is integrated
    # as a normalized Gauss function, lambda by adaptive quadrature.
    d=1+a-A+eps;h=2+i+k-A+eps
    def f(l):
        return l**i*(1-l)**k*(1-t*l)**(eps-A)*hyp2f1(1+eta,h,h+d,1-r*l)
    def g1(l):return (1-t*l)**eps*hyp2f1(1,eps,1+2*eps,1-r*l)
    def g2(l):return (1-t*l)**eps
    def integ(f):return quad(f,0,1,epsabs=1e-13,epsrel=1e-13,limit=400)[0]
    W=(1,g2(1),g1(1),eps*integ(lambda l:g1(l)/(l-1/t)),
       eps*integ(lambda l:g1(l)/(l-1/r)),eps*integ(lambda l:g2(l)/(l-1/r)))
    _,_,L=alpha(nu,eta,A,g)
    x=math.fsum(ratval(y,bp)*W[j]*math.prod(z**k for z,k in zip((t,1-t,u,1-u,1-t*u),p))
                for (p,j),y in L.items())
    y=integ(f)
    return x,y,abs(x-y)/(1+abs(y))
def checkangular(j,f,q,g,bp,u,w,n=180):
    a,c,*_=slope_i(j);e=float(bp)
    m=u+w-2*u*w;d=2*math.sqrt(u*w*(1-u)*(1-w))
    x,weights=roots_jacobi(n,e-.5,e-.5);weights=weights/np.sum(weights)
    z=m+d*x
    y=z**(a*e)*(1-z)**(c*e)
    W=[weights@y,(u-w)*(weights@(y/z)),(1-u-w)*(weights@(y/(1-z)))]
    ref=y*z**f*(1-z)**q
    if g:
        x,weights=roots_jacobi(n,e-1.5,e-1.5)
        weights=weights/np.sum(weights)*2*e/(2*e-1)
        z=m+d*x
        ref=z**(a*e+f)*(1-z)**(c*e+q)
    value=float(weights@ref)
    test=math.fsum(ratval(v,bp)*W[k]*u**i*w**l*(u-w)**h*(1-u-w)**t
                   for (i,l,h,t,k),v in angular(j,f,q,g).items())
    return float(test),value,abs(test-value)/(1+abs(value))
def run():
    A=set();H=set()
    for c,E in low():
        for j in range(3):
            for p,nu,eta,x,v in fullterms(c,E,1,2-j):
                g=int(p[9]);A.add((tuple(map(int,nu)),eta,x,g));H.add((j,int(p[2]),int(p[1]),g))
    out={}
    for bp in (Q(9,8),Q(13,9)):
        alphaerr=[];angerr=[]
        for t,u in [(.46,.23),(.64,.35)]:
            for key in sorted(A):
                x,y,e=checkalpha(*key,bp,t,u)
                alphaerr.append((e,key,t,u,x,y))
        for u,w in [(.84,.45),(.19,.47)]:
            for key in sorted(H):
                x,y,e=checkangular(*key,bp,u,w)
                angerr.append((e,key,u,w,x,y))
        print(bp,'alpha',len(alphaerr),max(alphaerr),'angles',len(angerr),max(angerr),flush=True)
        out[str(bp)]=dict(alpha=sorted(alphaerr,reverse=True),angles=sorted(angerr,reverse=True))
    (results/'v20jric_check.json').write_text(json.dumps(out,indent=1,default=str)+'\n',encoding='utf8')
if __name__=='__main__':run()
