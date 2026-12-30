"""Pointwise pole removal on the original DAK technical-cut support."""
import numpy as np,json
from scipy.optimize import brentq
from v8b_az import DAK,bilinear as s,ROOT
from v8b_group import A,W,combine
from v8b_caps import B,x,hmap

def event(I,K,G,L,X,q):
    """Antenna rest frame, q a unit direction for the old unresolved parton."""
    h=x(q,I[:3]/I[3])
    t=brentq(lambda t:hmap(t,X)-h,0,1,xtol=1.e-15,rtol=1.e-15)
    J=1/(hmap(t+1.e-24j,X).imag/1.e-24)
    a,b,c=DAK(X*t,X*(1-t),1-X)
    j=np.r_[q,1.]*X*I[3]
    si=b*t*X+c*(1-X);perp=j-X*((1-h)*I+h*K)
    i=(1-X*(1-t)-si)*I+si*K-perp*((b-c)/(a-c))
    k=I+K-i-j
    p=np.array([i,L,j,k,G])
    return p,J
def minimum(p):return min(s(a,b) for j,a in enumerate(p) for b in p[:j])
def SD(I,j,K):
    a,b,c=s(I,K),s(I,j),s(j,K);w=a+b+c
    return 2*a/(b*c)+((a*c+c*c)/b+b*a/c+2.5*w+.5*c)/w**2
def setup(ang=1.3):
    I=np.array([0.,0.,1.,1.])/6;K=np.array([0.,0.,-1.,1.])/6
    G=np.array([4/3,0.,0.,4/3]);L=.3*np.array([np.cos(ang),np.sin(ang),0.,1.])
    Q=I+K+G+L;norm=np.sqrt(s(Q,Q)/2)
    return tuple(v/norm for v in (I,K,G,L))
def geom(I,K,G,L):
    m,n=combine(I,G,K)
    d={k:v[:3]/v[3] for k,v in zip('IKGmnL',(I,K,G,m,n,L))}
    H=SD(I,G,K)*A(m,n,L)*W([m,n,L])
    return d,H
def polar(a):
    e=np.cross(a,np.array([.13,.26,.9]));e/=np.linalg.norm(e)
    return e,np.cross(a,e)
def direction(a,r,phi):
    e,b=polar(a)
    return (1-2*r*r)*a+2*r*np.sqrt(1-r*r)*(np.cos(phi)*e+np.sin(phi)*b)
def control(hard,X,q,lo,hi):
    d,H=geom(*hard)
    p,J=event(*hard,X,q);m=minimum(p)
    if not lo<m<=hi:return 0.,False
    for key,twin in (('m','n'),('n','m')):
        a,b,L=d[key],d[twin],d['L']
        r=np.sqrt(x(a,q))
        cap=.25*min(X,1-X,*[np.sqrt(x(a,d[k])) for k in ('I','K','L',twin)])
        if r>=cap:continue
        opposite=2*(a@q)*a-q
        p2,J2=event(*hard,X,opposite)
        if not lo<minimum(p2)<=hi:return 0.,False
        e=(q-(a@q)*a)/(2*r*np.sqrt(1-r*r))
        pole=e@(b/x(a,b)-L/x(a,L))/r
        return min(J,J2)/J*pole,True
    return 0.,False
def centre(p):
    u=p.copy();Q=u.sum(0)
    dot=u[:,:3]@Q[:3]
    u[:,:3]+=(dot/(Q[3]+1)-u[:,3])[:,None]*Q[:3]
    u[:,3]=u[:,3]*Q[3]-dot
    return u

def smooth(d,key,r,phi,jac_ratio):
    # Exact remainder, with the 1/r^2 monopole and the 1/r dipole
    # eliminated before floating point evaluation.
    twin='n' if key=='m' else 'm'
    a=d[key];u=np.sqrt(1-r*r)
    e,b=polar(a);v0=np.cos(phi)*e+np.sin(phi)*b
    q=direction(a,r,phi)
    def regular(leg):
        t=d[leg];H=x(a,t);w=1-2*H;v=t@v0
        return (u*v*v/H-r*w*v/H-r*v/(1+u)-w)/(H+r*r*w-r*u*v)+(1-jac_ratio)*v/(r*H)
    def E(z,y):
        return x(d[z],d[y])/(x(d[z],q)*x(d[y],q))
    return regular(twin)-regular('L')-E(twin,'L')-E('I','K')+E('I','L')+E('K','L')
def raw(hard,X,key,phi):
    """Compare local harmonic with original 90 subevents and physical tree."""
    from v6ab_probe import inspect
    d,H=geom(*hard);S=s(hard[0],hard[1]);fac=-H/(16*S*X*X)
    result=[]
    for r in [1.e-2,1.e-3,1.e-4,1.e-5,1.e-6,1.e-7]:
        q=direction(d[key],r,phi)
        p,J=event(*hard,X,q)
        v,ok=control(hard,X,q,1.e-10,1.)
        assert ok
        _,_,w,c=inspect(5,10,p=centre(p))
        F=float(w[0,0,:c[0]].sum());pair=float(w[0,0,[35,79]].sum())
        check=fac*B(d,q)-H*SD(p[0],p[2],p[3])/32
        _,J2=event(*hard,X,direction(d[key],r,phi+np.pi))
        smooth_pair=fac*smooth(d,key,r,phi,min(J,J2)/J)-H*SD(p[0],p[2],p[3])/32
        w[0,0,[35,79]]=0
        Fstable=smooth_pair+float(w[0,0,:c[0]].sum())
        y=dict(stable=Fstable,r=r,min_edge=minimum(p),raw=F,pair=pair,calc=check,counter=fac*v,smoothed=F-fac*v,
               relative=abs(pair-check)/(1+abs(pair)))
        result.append(y)
    return result
def cancellation(hard,X,key):
    """Test clipping by a true shell cutting the cap and compare opposite directions."""
    d,H=geom(*hard)
    a=d[key]
    radii=[.01,.022,.038]
    pairs=[]
    for r in radii:
        for t in range(32):
            q=direction(a,r,(t+.21)*np.pi/32)
            p,J=event(*hard,X,q)
            o=2*(a@q)*a-q
            p2,J2=event(*hard,X,o)
            pairs.append((q,J,o,J2,minimum(p),minimum(p2)))
    mi=np.array([p[-2:] for p in pairs])
    out=[]
    for low in [0.,np.percentile(mi,10),np.percentile(mi,33)]:
        err=[];count=0;removed=0
        for q,J,o,J2,x0,x1 in pairs:
            val,b=control(hard,X,q,low,1.)
            other,b2=control(hard,X,o,low,1.)
            assert b==b2
            count+=int(b)
            removed+=int((x0>low)!=(x1>low))
            err.append(abs(J*val+J2*other)/(1+abs(J*val)+abs(J2*other)))
        out.append(dict(lo=low,n=len(pairs),active=count,edge_crossings=removed,max=max(err)))
    return out
if __name__=='__main__':
    d={}
    for key in ['m','n']:
        h=setup(np.arctan2(.8,.6))
        a=raw(h,.37,key,.22)
        c=cancellation(h,.37,key)
        print(key,[(r['r'],round(r['raw'],4),round(r['smoothed'],4),round(r['stable'],4),'%.2e'%r['relative']) for r in a])
        print(c)
        d[key]=dict(approach=a,cancellation=c)
    (ROOT/'results/v9a_poles.json').write_text(json.dumps(d,indent=1)+'\n')
