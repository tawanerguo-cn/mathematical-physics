"""Quartic check and analytic continuation of one propagator in the shared azimuth."""
from itertools import combinations
from mpmath import mp
from flint import arb,arb_series,ctx
from v20np5fa_hard import select,scalars
from v20np5fa_kernels import save
import numpy as np

def parameters(c,z,raw,angle,cluster):
    p,q,e,_=scalars(c,*raw,angle)
    m,n=map(int,c[:2])
    def sums(C):
        L=[j for j in C if j not in (m,n)]
        U=mp.fsum(e[j]*abs(q[j])**2 for j in L)
        V=mp.fsum(e[j]*abs(p[j])**2 for j in L)
        W=mp.fsum(e[i]*e[j]*abs(p[i]*q[j]-q[i]*p[j])**2 for i,j in combinations(L,2))
        return U,V,W
    U,V,W=sums(range(5))
    u,v,w=sums(cluster)
    K=(U*V-W)/(1-z)
    return U,V,K,U-u,V-v,w-V*u-U*v+U*V+K,(U-u)*(V-v),K-U*V

def harmonic(c,z,raw,cluster):
    f=lambda t:parameters(c,z,raw,t,cluster)
    coeff=[(a,2*b-a-d,d)for a,b,d in zip(f(0),f(mp.pi/2),f(mp.pi))]
    for t in [mp.mpf('.23'),mp.mpf('2.29'),mp.mpf('-1.87')]:
        x=mp.tan(t/2)
        assert max(abs((u+v*x+w*x*x)/(1+x*x)-y)for (u,v,w),y in zip(coeff,f(t)))<mp.sqrt(mp.eps)
    return coeff

def quartic(coeff):
    def prod(a,b):
        return [sum(a[j]*b[i-j]for j in range(3)if 0<=i-j<=2) for i in range(5)]
    return [u-4*v for u,v in zip(prod(coeff[5],coeff[5]),prod(coeff[2],coeff[6]))]

def local(coeff,mid,width,rev):
    # Integrate both sheets of Y analytically before expanding the remaining
    # logarithm of the ratio of distances from the two roots.
    t=arb_series([mid,width])
    t2=t*t
    den=1+t2
    vals=[]
    for u,v,w in coeff:
        if rev:u,w=w,u
        vals.append((u+v*t+w*t2)/den)
    U,V,K,a,b,B,j,G=vals
    D=(B*B-4*K*j).sqrt()
    r=2*K*b/(B+D);s=(B+D)/(2*a)
    l=V;h=K/U
    ratio=(h-r)*(s-l)/((s-h)*(l-r))
    v=2*width*ratio.log()/(den*D)
    return sum((2*v[k])/(k+1)for k in range(0,ctx.cap,2))

def period(coeff,panels,terms):
    old=ctx.dps,ctx.cap
    try:
        ctx.dps=65;ctx.cap=terms
        a=[[arb(mp.nstr(t,70))for t in row]for row in coeff]
        h=arb(1)/panels
        q=sum(local(a,(2*i+1-panels)*h,h,rev)for rev in (False,True)for i in range(panels))
        return q/(2*arb.pi())
    finally:
        ctx.dps,ctx.cap=old

def direct(c,z,raw,C,n):
    t,g=np.polynomial.legendre.leggauss(n)
    ans=0.
    for u,w in zip(t,g):
        U,V,K,a,b,B,j,G=map(float,parameters(c,z,raw,mp.pi*u,C))
        assert G>0
        r=(K/U-V)/2
        Y=V+r*(1+t)
        ans+=w*r/2*sum(g/(-a*Y**2+B*Y-K*b))
    return ans

def run():
    with mp.workdps(78):
        c=select()[-1]
        z=mp.mpf('.75')
        raw=list(map(mp.mpf,['.34','.46','.29','.37','1.42']))
        C=(0,1,2)
        t=harmonic(c,z,raw,C)
        g=t[-1]
        assert g[0]>0 and g[2]>0 and g[1]*g[1]<4*g[0]*g[2]
        p=quartic(t)
        roots=mp.polyroots(p[::-1],maxsteps=350,extraprec=60)
        separation=min(abs(r-s)for r,s in combinations(roots,2))
        assert separation>mp.mpf('1e-8')
        a=period(t,8,18);b=period(t,12,30)
        u=direct(c,z,raw,C,60);v=direct(c,z,raw,C,96)
        print('quartic',p,'period',a,b,'direct',u,v,flush=True)
        assert abs(float(b)-v)<2e-12
        save('curve',dict(scope='One genuine three-leg subchain scalar 1/S_C. No numerator or angular density.',
            chart=c.tolist(),z=float(z),cluster=C,coordinates=list(map(float,raw)),
            quartic_ascending=[mp.nstr(v,40)for v in p],root_separation=float(separation),
            period_8_18=a.str(40),period_12_30=b.str(40),Gauss60=u,Gauss96=v))
if __name__=='__main__':run()
