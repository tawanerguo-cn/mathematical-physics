"""Secondary-detector moment in the Abelian secondary current correction."""
from pathlib import Path
from functools import lru_cache
from mpmath import mp
import json
ROOT=Path(__file__).resolve().parents[1]

def prod(r):
    l=mp.log1p(r)-mp.log1p(-r); a=r*r-1
    x=2/(1+r)
    t=(a-2)*l+6*r; u=(a*a+2)*l+2*r**3-6*r
    i=[4*l/r,-4*l/r,2*(1-a)*l/r-4,a*l/r,a*a*l/(4*r)]
    p=[-16*t,16*t,8*u,-4*a*t,-a*a*t]
    sumk=lambda h:mp.fsum(c*x**k/k for k,c in enumerate(h,2))
    return sumk(i),sumk(p)/(32*r**3)

def decay(w):
    with mp.extradps(10+int(-4*mp.log10(w))):
        l=mp.log1p(-w)
        main=(3-2*w)*(3*w*(2-3*w)+2*(2*w*w-6*w+3)*l)/((1-w)*w**4)
        aux=(w*(6-5*w)+2*(1-w)*(3-w)*l)/(w**3*(1-w))
    return +main,+aux

def grid(N,p):
    b,g=mp.gauss_quadrature(N,'legendre')
    for x,t in zip(b,g):
        y=(1+x)/2
        h=y**p/2
        v=t*p*h/(2*y)
        yield h,v
        yield 1-h,v

def at_r(r,inner):
    R=1-r*r
    i,a=prod(r)
    d=mp.atanh(r)/r
    z0=R*d
    z2=R*(3*(d-1)/r**2-d)
    bss=i*(1-z0)-a*z2
    J=K=U=0
    for w,q,p in inner:
        x=r*mp.sqrt(w)
        y=mp.sqrt(R+x*x)
        k=mp.asinh(x/mp.sqrt(R))/(x*y)
        h=(k-1+2*(1-w)*(1-d))/r**2
        J+=q*(z0-R*w*k)
        K+=q*(z2-R*w*(3*h-k))
        U-=p*12*R*w*(h-(d-1)/r**2)
    return r*r/6*mp.matrix([bss,i*J,a*K,a*U])

def integrate(n,p,dps):
    with mp.workdps(dps):
        nodes=list(grid(n,p))
        inner=[(w,m*x,m*y) for w,m in nodes for x,y in [decay(w)]]
        parts=sum((m*at_r(r,inner) for r,m in nodes),mp.zeros(4,1))
        b,j,k,u=parts
        c=3*b/2+j+k+u
        ref=(mp.mpf(142)/135+7*mp.pi**2/18-18*mp.zeta(3)/5)/6
        return dict(N=n,p=p,dps=dps,moment=str(c),Bss=str(b),Bss_residual=str(b-ref),components=list(map(str,parts)),six_times=str(6*c))

if __name__=='__main__':
    out=[]
    for n,p,dps in ((16,4,48),(32,5,58),(48,6,70),(72,7,85)):
        obs=integrate(n,p,dps)
        out.append(obs)
        print(n,obs['moment'],obs['Bss_residual'],flush=True)
        (ROOT/'results/abmom.json').write_text(json.dumps(out,indent=2))
