"""Direct fixed-(r,s,b) comparison: 3D Euler vs 2D star vs six moments, plus the flat connection."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from v20rfseven_guard import install
if __name__=='__main__':install(885)
from v20backdual_star_ibp import *
import numpy as np
from scipy.special import gamma
from math import pi,sqrt
beta=.25
def rules(n):
    a,b=np.polynomial.legendre.leggauss(n)
    return (a+1)/2,b/2
def patches(p,n):
    q,w=rules(n)
    t=q[None,:]**2;W=2*q[None,:]*w[None,:]*w[:,None]
    for i,v in enumerate(p):
        for sign in (-1,1):
            free=not 0<=i+sign<4
            d=abs(v-p[i-sign]if free else v-p[i+sign])/2
            z=q[:,None]
            r=d*(z**-2-1)if free else d*z
            h=2*d*z**-3 if free else d
            for k in (False,True):
                u,y=(r*t,r)if k else (r,r*t)
                yield [v-a+sign*u for a in p],y,W*h*r
            if not free:
                yield [v-a+sign*d*t for a in p],d*z**-2,W*2*d*d*z**-3
def angular_direct(r,s,n,labels=()):
    p=(0.,1.,1+s,1+s+r)
    m=np.zeros(6);t=defaultdict(float)
    C=gamma(.5+beta)/(sqrt(pi)*gamma(1+beta))
    for X,y,W in patches(p,n):
        D=[x*x+y*y for x in X]
        u=W*2/(pi*C)*(y*y/prod(D))**beta
        for j,(a,c)in enumerate(EDGES):m[j]+=np.sum(u*(X[a]*X[c]+y*y)/(D[a]*D[c]))
        for h,N in labels:t[h,N]+=np.sum(u*y**(2*h-2)/prod(z**i for z,i in zip(D,N)))
    return m,t
def direct_euler(r,s,n,labels):
    # Homogeneity fixes max(W)=1. The next largest W extracts every small scale.
    d,w=rules(n)
    rho=d[:,None,None];u=d[None,:,None]**4;v=d[None,None,:]**4
    w3=16*w[:,None,None]*w[None,:,None]*w[None,None,:]
    out=defaultdict(float)
    for i,k in permutations(range(4),2):
        l,m=[j for j in range(4)if j not in (i,k)]
        W=[None]*4;W[i]=1.;W[k]=rho;W[l]=rho*u;W[m]=rho*v
        z,y,x=1/(s*W[1]),1/(r*s*W[2]),1/(r*W[3])
        U=r*s*x*y*z+r*x*y+s*y*z+x*z
        V=(r+s)**2*y+(1+s)**2*x*z+s*x+r*z+r*x*y+s*(1+r+s)**2*y*z
        # W0=1 would give this factor. Here the common powers are restored
        # by the projective integrand rather than by direct rescaling x,y,z.
        S=sum(W)
        pos=(0,1,1+s,1+s+r)
        D=sum(W[a]*W[c]*(pos[c]-pos[a])**2 for a,c in EDGES)
        if i==0:
            assert np.max(abs(U/(r*s*x*y*z*S)-1))<2.e-14
            assert np.max(abs(V/(r*s*x*y*z*D)-1))<2.e-14
        for h,N in labels:
            j=sum(N)-h
            Y=w3*rho**(h-N[i]-1)*u**N[l]*v**N[m]
            U0=2*h-sum(N)
            out[h,N]+=np.sum(Y*S**(2*beta-U0)*(D/rho)**(-3*beta-j))
    return out
def asnum(h):
    return sum(float(q)*beta**i for i,q in enumerate(h.coeffs()))
def exp0(x):return asnum(x.u)/asnum(x.v)
def reduce_angle(H,N,r,s,K):
    t=(r+s)/(1+r+s);w=s/(r+s)
    v=(t,1-t,w,1-w,1-t*w,1-t*(1-w))
    main=0;pole=0
    for i,j,a,d,(sg,g)in geom(N,H):
        for (l,y),(u,z)in moment2(i,j,a,d).items():
            weight=sg*prod(x**(e+f)for x,e,f in zip(v,g,y))*K[l]
            pole+=weight*exp0(u);main+=weight*exp0(z)
    return main*(-.25)**(H-1),pole
def test(r,s,n):
    labels=sorted(set((h,N)for N,h,u,p in raw_star()))
    m,a=angular_direct(r,s,n,labels)
    e=direct_euler(r,s,n//2,labels)
    bdiff=pole=ediff=cdiff=0.
    for h,N in labels:
        y,z=reduce_angle(h,N,r,s,m)
        bdiff=max(bdiff,abs(y/a[h,N]-1));pole=max(pole,abs(z))
        j=sum(N)-h
        pref=prod(gamma(i+beta)for i in N)/gamma(j+3*beta)/gamma(1+beta)
        pref/=prod(.5+beta+q for q in range(h-1))
        ediff=max(ediff,abs(e[h,N]/(a[h,N]*pref)-1))
    p=(0,1,1+s,1+s+r)
    for i in range(4):
        c=prod(abs(p[i]-x)**(-2*beta)for j,x in enumerate(p)if j!=i)
        cdiff=max(cdiff,abs(beta*sum(m[ix(i,j)]for j in range(4)if j!=i)/c-1))
    x=0.
    for j in range(2):
        h=.0002
        q=[angular_direct(r+t*h*(1-j),s+t*h*j,n)[0]for t in (-2,-1,1,2)]
        d=(q[0]-8*q[1]+8*q[2]-q[3])/(12*h)
        v=sum(np.array(L(i,k).tolist(),dtype=float)*int(k>=3-j>i)/(p[k]-p[i])for i,k in EDGES)
        x=max(x,float(np.max(abs(d-beta*v@m))))
    for i,j,k in permutations(range(4),3):
        X=L(i,j);Y=L(j,k)+L(i,k)
        assert X*Y==Y*X
    for i,j,k,l in permutations(range(4),4):
        X=L(i,j);Y=L(k,l)
        assert X*Y==Y*X
    return dict(r=r,s=s,b=beta,templates=len(labels),n=n,
        angular_ibp_rel=float(bdiff),diagonal_pole_abs=float(pole),schwinger_rel=float(ediff),
        row_sum_rel=float(cdiff),connection_abs=float(x))
def run():
    v=[]
    for r,s in ((1.,1.),(.8,1.25)):
        d=test(r,s,72)
        print(d,flush=True)
        assert d['templates']==50 and d['connection_abs']<1.e-8
        assert all(d[k]<5.e-11 for k in ('angular_ibp_rel','diagonal_pole_abs','schwinger_rel','row_sum_rel'))
        v.append(d)
    (results/'v20backdual_star_check.json').write_text(json.dumps(v,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':run()
