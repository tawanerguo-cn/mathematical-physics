"""Four-dimensional angular finite part of the fraction-subtracted mixed face.
The edge ordering in each angular chart is i<j, with t=A_i/A_j.
Only two geometric quadratures survive. No CDR endpoint reconstruction."""
from v14fraction import mp,marked,geom,ds,samples,iv,json,root,cols
from scipy.special import betainc,spence,gammaln,roots_legendre
import numpy as np
from math import pi,log,sqrt,exp,acos
from functools import lru_cache
li=lambda x:spence(1-x)
Z2=pi*pi/6;Z3=1.2020569031595942854
def full(X,Y):
    a=max(X,Y);b=min(X,Y)
    return log(a),sqrt(b/a)
def moments(t,a,b):
    # B = |sqrt(a)-sqrt(bt) exp(i phi)|^2, D = 1+t+B.
    X=a;Y=b*t;M=min(t,1)
    j=sqrt(X);k=sqrt(Y)
    u=(j+k)**2;v=(j-k)**2
    h=1+t;d=u+h
    L=2*log((sqrt(d)+sqrt(v+h))/2)
    q=4*j*k/(sqrt(d)+sqrt(v+h))**2
    if v>=M:
        m=log(M)-L
        return np.array([L,m,m*m+2*li(q*q)])
    U,r=full(X,Y)
    m=U-L
    V=m*m+2*(li(q*q)+li(r*r)-2*li(q*r))
    if u<=M:return np.array([L,m,V])
    # Replace log B by log M on the complementary arc B >= M.
    cut=(u-M)/(4*j*k);rate=1-M/u
    N=max(6,int(-40/log(rate))+1) if rate>1e-16 else 6
    n=np.arange(N+1,dtype=float)
    D=np.empty(N+1);B=np.empty(N+1)
    D[0]=log(M/d);B[0]=log(u/d)
    D[1:]=((u-M)/d)**n[1:]/n[1:]
    B[1:]=D[1:]-rate**n[1:]/n[1:]
    # moments of (cos^2(phi/2)/cut)^n on the arc
    # use incomplete beta or its positive hypergeometric series for very small cut
    if N*(-log(cut))<630:
        W=np.exp(gammaln(n+.5)-gammaln(n+1)-.5*log(pi)-n*log(cut))*betainc(n+.5,.5,cut)
    else:
        from scipy.special import hyp2f1
        W=sqrt(cut)/pi*hyp2f1(.5,n+.5,n+1.5,cut)/(n+.5)
    return np.array([L,m+W@(D-B),V+W@np.convolve(D-B,D+B)[:N+1]])
@lru_cache(None)
def rule(n):
    u,w=roots_legendre(n)
    return (u+1)/2,w/2
def phi(t,a,b,n):
    # Direct unsummed logs on actual arcs, clustered at phi=0.
    h=sqrt(a);k=sqrt(b*t)
    M=min(t,1)
    c=2*np.arcsin(sqrt(max(0,min(1,(M-(h-k)**2)/(4*h*k)))))
    u,w=rule(n)
    out=np.zeros(3)
    for p,q in [(0,c),(c,pi)]:
        if q<=p:continue
        y=p+(q-p)*u**4
        B=(h-k)**2+4*h*k*np.sin(y/2)**2
        L=np.log(1+t+B)
        v=np.log(np.minimum(M,B))-L
        out+=np.array([L,v,v*v])@(w*4*u**3*(q-p)/pi)
    return out
def walls(a,b):
    # all changes of min(1,t,B) and B=0
    s={0.,log(a/b)}
    for x,y,sgn in [(a,b,1),(b,a,-1)]:
        for d in [1+sqrt(y),abs(1-sqrt(y))]:
            if d>0 and x<d*d:s.add(sgn*log(x/d**2))
    return sorted(s)
def Lclosed(a,b):
    return Z2+.5*log((1+b)/(1+a))**2-li(a*b/((1+a)*(1+b)))
def angular(a,b,n,raw=False,R=32):
    out=np.zeros(3)
    U,W=rule(n)
    cuts=sorted({-R,R,*[l for l in walls(a,b) if abs(l)<R]})
    for x,y in zip(cuts,cuts[1:]):
        for u,w in zip(U,W):
            l=x+(y-x)*np.sin(pi*u/2)**2;t=exp(l)
            L=log(1+a) if l<0 else l+log(1+b)
            m=min(0,l)-L
            f=phi(t,a,b,80) if raw else moments(t,a,b)
            out+=w*(y-x)*pi/2*np.sin(pi*u)*(f-[L,m,m*m])
    return out
def const(gluon,F,N,f):
    p1=N if gluon else 2*F-N
    R=[f-2*N,N-2*f,2*f-N] if gluon else [-F-N/2,N-F]
    return p1*Z3+sum(c*(1/(j+1)**3-Z2/(j+1)) for j,c in enumerate(R))
def markcheck(gluon,F,N,f):
    mp.dps=65
    D=-mp.mpf(11)*N/6+mp.mpf(2)*f/3 if gluon else -mp.mpf(3)*F/2
    p0=N
    p1=N if gluon else 2*F-N
    R=[f-2*N,N-2*f,2*f-N] if gluon else [-F-N/2,N-F]
    c=-(p0+p1)*mp.zeta(2)-sum(mp.mpf(w)/(j+1)**2 for j,w in enumerate(R))
    def fun(x):
        return marked(mp.exp(x),gluon,F,N,f)+marked(mp.exp(-x),gluon,F,N,f)-(p0*x*x/2+D*x+c)
    u,w=rule(80)
    v=mp.fsum(40*wi*fun(mp.mpf(x)*40)for x,wi in zip(u,w))
    return float(abs(v-const(gluon,F,N,f)))
def color(H,integ,F,N,f):
    out=np.zeros(3)
    for g in range(3):
        Q=N if g==0 else F
        D=-11*N/6+2*f/3 if g==0 else -1.5*F
        l,r=[j for j in range(3) if j!=g]
        T=(2*H[l,r]+H[l,g]**2+H[r,g]**2)/(H[l,g]*H[r,g])
        for (i,j),(L,M,V) in zip(ds,integ):
            c=N if g in (i,j) else 2*F-N
            A=-const(g==0,F,N,f) if i==0 else Z2*D
            out+=T*c/3*np.array([A-D*L-Q*V,-2*Q*M,0])
    return out
def run():
    H=np.array(geom()[2],float)
    rows=[];integ=[]
    for i,j in ds:
        k=3-i-j
        a=H[i,k]/H[i,j];b=H[j,k]/H[i,j]
        low=angular(a,b,42);hi=angular(a,b,82,R=36);ref=angular(a,b,60,True,R=33)
        exact=Lclosed(a,b)
        integ.append([exact,*hi[1:]])
        rows.append(dict(edge=[i,j],a=a,b=b,mean=hi.tolist(),L=exact,change=float(max(abs(low-hi))),check=float(max(abs(hi-ref)))))
    tests=[]
    for a,b in [(.42,.36),(2.,2.),(.009,.28),(3.,.2)]:
        for t in [a/b,.04,.5,1.,3.,20.]:
            tests.append(float(max(abs(phi(t,a,b,120)-moments(t,a,b)))))
    return dict(scope='4d fixed hard kinematics. Sequential finite part in fraction then angular ratio t, subtraction split at t=1. Remaining soft endpoint not restored.',colors=cols,edges=rows,
        polynomial=(iv@np.array([color(H,integ,*v) for v in samples])).astype(float).tolist(),phi=max(tests),marked=[markcheck(g,1,3,2) for g in [False,True]])
if __name__=='__main__':
    q=run()
    print(q)
    (root/'results/v14direction.json').write_text(json.dumps(q,indent=1)+'\n')
