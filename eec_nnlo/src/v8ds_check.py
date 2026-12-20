"""Full-D5 rays through simultaneous physical and shifted 34 collinear surfaces."""
from mpmath import mp
import json
from v7ds_check import ref, P,J,mdot,v5ad4,ROOT,stable_probe,event
from v6ds_check import dak

import numpy as np
import math
from numpy.polynomial.legendre import leggauss
def projected(k,w):
    h2=1-w*w
    c=(k*w)**2/((1-k*k)*h2)
    L=np.log1p(np.sqrt(h2))-np.log(w)
    I=L/np.sqrt(h2)
    J=(I-1)/h2
    K=(J-1/3)/h2
    short=(h2<.015)
    if np.any(short):
        def moments(j):return sum(h2**m/(2*j+2*m+1) for m in range(11))
        I,J,K=(np.where(short,moments(j),v) for j,v in enumerate([I,J,K]))
    return c*J+(1-c)*(I-J)/2-c**2*K-3*c*(1-c)*(J-K)-3*(1-c)**2*(I-2*J+K)/8
def integrate(n):
    # k=(1-Y)/(1+Y) = cos(theta), w=sin(theta)*r
    x,g=leggauss(n)
    r=((1+x)/2)**4
    gr=2*g*((1+x)/2)**3
    t=np.pi*(x+1)/2
    k=np.cos(t)
    s=np.sin(t)
    cc=projected(k[:,None],s[:,None]*r[None,:])
    B=-8*np.pi/2*(g@(s*s*(cc@gr)))
    A=-16*math.pi/3
    return A,B,A+B,A+B+5*math.pi**3/8


def direct(n=96):
    """Test (8) against the four-dimensional unaveraged light-cone current."""
    z,g=leggauss(n)
    x=(z[:,None]+1)/2
    y=1-x
    phi=np.pi*(np.arange(2*n)+.5)/n
    rows=[]
    for Y,u in ((.38,.16),(1.2,.48),(7.,1.7)):
        R=np.sqrt(Y-u)
        b=x*R**2+y*u+2*R*np.sqrt(x*y*u)*np.cos(phi)
        B=Y-b
        V=2*(u*Y-(x*B-y*b)**2)/(u*u*Y*Y)*2*(x*b/(x+b)+y*B/(y+B))
        H=4*(x*x+y*y)/(u*(1+Y-u))
        raw=float((g/2)@(V-H).mean(axis=1))
        k=(1-Y)/(1+Y)
        w=2*np.sqrt(u)/(1+Y)
        avg=float(-8/(3*(1+Y)*(1+Y-u))-16/(1+Y)**3*projected(k,w))
        rows.append([Y,u,raw,avg,abs(raw-avg)])
    return rows

def make(x,R,s,e):
    k=x*R+mp.sqrt(x*(1-x))*s*e
    return x*J+mp.fdot(k,k)/x*P+mp.matrix([0,*k,0])

def rays(prog):
    pts=[];cfg=[]
    R=mp.matrix([3,4])/7
    n=mp.matrix([5,12])/13
    e0=mp.matrix([8,-15])/17
    rot=lambda e:mp.matrix([-e[1],e[0]])
    for role in ('ordered','transition','low_b','fraction','soft_end'):
        for h in range(1,6):
            s=mp.mpf(10)**(-h)
            u=s*s
            c=mp.mpf('.02')
            rho=mp.mpf('.003')
            x=mp.mpf('.37') if role!='fraction' else s/3
            if role=='soft_end':x=u/3
            y=1-x
            if role=='ordered':
                rho=mp.mpf('.0002')
                t=16
            if role in ('fraction','transition','soft_end'):
                # Shift the smaller leg in one assignment. Never set n exactly parallel to e.
                def calc(t):
                    return mp.sqrt(t/rho)*t/(t+c*x)-s*mp.sqrt(x/y)
                l,r=0,1
                for i in range(200):
                    m=(l+r)/mp.mpf(2)
                    if calc(m)<0:l=m
                    else:r=m
                t=(l+r)/2
            lam=rho*c
            if role=='low_b':t=mp.mpf('1.1')*lam*u
            if role=='soft_end':t=max(t,mp.mpf('1.1')*lam*u)
            b=t*lam
            jj=[];ratio=[]
            for a in (1,-1):
                e=e0
                for i in range(4):
                    p,k=make(x,R,s,e),make(y,R,-s,e)
                    g=c*P+b*J+mp.matrix([0,*(a*n*mp.sqrt(b*c)),0])
                    Q=[P,J,lam*p,lam*k,g]
                    ratio.append(min(mdot(q,r) for i,q in enumerate(Q) for r in Q[:i] if not(i==3 and r is Q[2]))/(lam**2*u))
                    _,K=dak(P,g,p*lam)
                    jj.append(mdot(k,K)/lam/u)
                    pts.append(event(lam,b,c,a*n,p,k))
                    e=rot(e)
            cfg.append([role,h,x,b*c*lam**3,t,min(jj),min(ratio)])
    obs=ref.evaluate(prog,pts,2)
    out=[]
    for i,(role,h,x,w,t,j,rmin) in enumerate(cfg):
        raw=[w*(a-b-d) for a,b,d in obs[8*i:8*i+8]]
        out.append([role,h,*map(float,[x,t,j,rmin,raw[0],sum(raw[:4])/4,sum(raw)/8])])
    return dict(columns=['cone','minus_log10_sqrt_u','x','t','min_shifted_j_over_u','next_over_min','unpaired','four_phi','four_phi_two_n'],rows=out)

def run():
    with mp.workdps(85):
        old=v5ad4.WORK
        try:
            v5ad4.WORK=ROOT/'build/d8'
            ref.build(True)
            rows=rays(stable_probe())
            rows['M0_quad']=[[n,*map(float,integrate(n))] for n in [24,48,96,192]]
            rows["M0_inner"]=direct()
            return rows
        finally:
            v5ad4.WORK=old
if __name__=='__main__':
    out=run()
    (ROOT/'results/v8ds_check.json').write_text(json.dumps(out,indent=2)+'\n')
    for r in out['rows']:print(r[0],r[1],*('%10.5g'%a for a in r[3:]))
