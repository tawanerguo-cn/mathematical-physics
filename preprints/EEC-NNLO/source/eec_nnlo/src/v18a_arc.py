"""Exactly integrate the projected six-current on any azimuthal cut arcs."""
from math import pi,acos,sqrt,log
from cmath import exp,phase,log as clog
from scipy.integrate import quad
from pathlib import Path
import json
# m,n,I,K,L,G. Only hard I K L G enter the raw cut.
edges=[(0,1,1),(2,3,-1),(0,4,-1),(1,4,-1),(2,4,1),(3,4,1)]
def arcs(z,R,h):
    # Z = tan(theta/2) exp(i phi), h_a = delta/(eta x_a)
    out=[(0.,2*pi)]
    for b,t in zip(z[2:],h,strict=True):
        if t<=0:continue
        d=2*sqrt(R)*abs(b)
        c=R+abs(b)**2-t*(1+R)*(1+abs(b)**2)
        if c>=d:continue
        if c<=-d:return []
        w=acos(c/d);v=phase(b)%(2*pi)
        for k in (-1,0,1):
            a=v+2*pi*k-w;e=a+2*w
            out=[(x,y)for l,u in out for x,y in ((l,min(u,a)),(max(e,l),u))if x<y]
    return out
def pair(b,c,R,l,u):
    d=c.conjugate()
    r=sqrt(R);x=r*exp(1j*l);y=r*exp(1j*u)
    if R==b*d:
        return ((1/(y-b)-1/(x-b))/(1j*d)).real
    p=1j*(u-l)
    a=p+clog(1-b/y)-clog(1-b/x) if abs(b)<r else clog(1-y/b)-clog(1-x/b)
    f=clog(1-d*y/R)-clog(1-d*x/R) if abs(c)<r else p+clog(1-R/(d*y))-clog(1-R/(d*x))
    return ((a-f)/(1j*(R-b*d))).real
def reduced(z,R,h):
    return -2/pi*sum(s*pair(z[i],z[j],R,l,u)for l,u in arcs(z,R,h)for i,j,s in edges)
def slab(z,a,b):
    """Full-circle strip with no raw holes; split first at each |z_i|^2."""
    pts=sorted({a,b}|{abs(w)**2 for w in z if a<abs(w)**2<b})
    tot=0
    for l,u in zip(pts,pts[1:]):
        for i,j,s in edges:
            c=z[i]*z[j].conjugate()
            t=int(abs(z[i])**2<=l)+int(abs(z[j])**2<=l)-1
            if t:tot-=4*s*t*log(abs((u-c)/(l-c)))
    return tot
def direct(z,R,h):
    def f(phi):
        w=sqrt(R)*exp(1j*phi)
        return sum(s*abs((z[i]-z[j])/((w-z[i])*(w-z[j])))**2 for i,j,s in edges)/pi
    return sum(quad(f,l,u,epsabs=1e-11,epsrel=1e-11)[0]for l,u in arcs(z,R,h))
def verify():
    z=[.12+.3j,1.4+.6j,-.51-.2j,.65+.24j,.84-1.2j,-.8+.6j]
    h=[.12,.21,.33,.18]
    e=[]
    for R in [.015,.055,.095,.12,.3,.4,.52,.7,.99,1.3,2.1,2.7,3.4,7.,9.]:
        e.append([R,len(arcs(z,R,h)),direct(z,R,h),reduced(z,R,h)])
    err=max(abs(x-y)for _,_,x,y in e)
    pts=[abs(w)**2 for w in z]
    radial=quad(lambda R:reduced(z,R,[0]*4),.01,10,points=pts,epsabs=1e-11,epsrel=1e-11)[0]
    exact=slab(z,.01,10)
    assert max(err,abs(exact-radial))<1e-9
    return dict(arcs=e,max_error=err,full=[exact,radial])
if __name__=='__main__':
    v=verify();print(v)
    (Path(__file__).resolve().parents[1]/'results/v18a_arc.json').write_text(json.dumps(v)+'\n')
