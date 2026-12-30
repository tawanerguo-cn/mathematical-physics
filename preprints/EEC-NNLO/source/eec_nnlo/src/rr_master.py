"""Measured five-particle scalar in the eikonal times secondary-splitting family.
See derivations/rr_master.md. Overall phase space factor removed by definition.
"""
from flint import arb_series as Series,arb,ctx
from pathlib import Path
import numpy as np
from scipy.special import roots_jacobi
from math import log,ceil
import mpmath as mp
import json
ROOT=Path(__file__).resolve().parents[1]
def beta(a,b):
    return a.gamma()*b.gamma()/(a+b).gamma()
def analytic(z,n):
    ctx.dps=45;ctx.cap=4
    e=Series([0,1]);h=3-2*e;A=2*h;z=arb(z)
    # e^2 times common prefactor
    phase=z**(1-e)*(1-z)**(-e)*beta(h,h)
    outside=phase*3*(1-2*e)*(1-2*e).gamma()*(1-e).gamma()/(1-3*e).gamma()
    # analytic continuation part proportional to (zm)^(-1-e)
    C=-(1-e).gamma()*(1+e).gamma()*A.gamma()*(1-3*e).gamma()/(3*(A-3*e).gamma())
    term=ans=Series([1])
    for k in range(n):
        term*=z*(h+k)**2*(A+k)/((k+1)*(A+k)*(A-3*e+k))
        ans+=term
    singular=outside*C*z**(-1-e)*(1-z)**e*ans
    # The 3F2 above has a common numerator/denominator parameter and reduces to 2F1.
    # The regular solution needs only the first derivative of its moments.
    ld=np.longdouble
    z0=ld(z.mid().str(39,radius=False))
    j=np.arange(n+8,dtype=ld)
    H=np.zeros_like(j);H[1:]=np.cumsum(1/j[1:])
    U=1/(j+6)
    dU=U[:n+1]*(4*U[:n+1]+2*H[6:n+7])
    arr=np.zeros(n+1,dtype=ld);der=arr.copy()
    a=ld(1);d=ld(0)
    coeff=[];diff=[]
    for k in range(n+1):
        coeff.append(a); diff.append(d)
        r=ld(k+3)**2/((k+1)*(k+6))
        d=r*(d+a*(-ld(4)/(k+3)+ld(4)/(k+6)))
        a*=r
    coeff=np.array(coeff);diff=np.array(diff)
    ans0=ld(0);ans1=ld(0)
    for k in range(n+1):
        # Update S_{l,k} for l=0..k
        i=slice(0,k+1)
        arr[i]+=U[k]
        der[i]+=dU[k]+U[k]*H[k::-1]
        ck=1/(j[k::-1]+1)
        dck=ck*(1-H[k+1:0:-1])
        ans0+=(coeff[i]*ck @ arr[i])*z0**k
        ans1+=((diff[i]*ck+coeff[i]*dck)@arr[i]+coeff[i]*ck@der[i])*z0**k
    reg=outside*e**2/(1+e)*Series([arb(str(ans0)),arb(str(ans1))])
    return [float((singular+reg)[k].mid()) for k in range(4)]
def D5(z,n):
    # Direct angular reduction in 5 dimensions. r moment = 2; angular coefficient = 8.
    h=4
    def grid(a,b):
        x,w=roots_jacobi(n,a,b)
        return (x+1)/2,w/2**(a+b+1)
    t,w=grid(3,3)
    r,v=grid(0,0);u=1-r*r;v=2*r*v*u**7
    s=(1-z)/(1-z*u)
    amp=np.arctan2(np.sqrt(1-z),r*np.sqrt(z))*(1-z*u)/(np.sqrt(z*(1-z))*r)
    # residual m power is +1 in 5 dimensions
    return 16*z**1.5*(1-z)**.5*((v*amp*(1-u)/(1-z*u))@((1-z*np.outer(u,t))**(-h)@w))
def D5series(z,n):
    # Independent connection formula using a convergent positive z-series
    import scipy.special as sp
    a=8.;h=4.;e=-.5
    g=np.arange(n+1)
    def poch(x):return sp.gammaln(x+g)-sp.gammaln(x)
    d=np.exp(2*poch(h)-poch(a)-poch(1))
    c=np.exp(poch(1)-poch(2+e));f=np.exp(poch(1+e)-poch(1))
    s=np.zeros(n+1);ans=0.
    for j in range(n+1):
        s[:j+1]+=sp.beta(a+j,1-2*e)*f[j::-1]
        ans+=z**j*((d[:j+1]*c[j::-1])@s[:j+1])
    sing=sp.gamma(1-e)*sp.gamma(1+e)*z**(-1-e)*(1-z)**e*sp.beta(a,-3*e)*sp.hyp2f1(h,h,a-3*e,z)
    return 16*z**1.5*(1-z)**.5*sp.beta(h,h)*(sing+e/(1+e)*ans)
def run():
    out={}
    for x in (ROOT/'data/nine_z.txt').read_text().split():
        z=float(x)
        n=ceil(43/-log(z))
        f=analytic(x,n);g=analytic(x,max(5,int(n*.77)))
        h=D5(z,110);j=D5series(z,n)
        lead=-float(mp.beta(3,3)*mp.hyp2f1(3,3,6,z))
        assert abs(f[0]/lead-1)<1e-12 and abs(h/j-1)<2e-10,(z,f[0],lead,h,j)
        out[x]=dict(eps_m3_to_zero=f,N=n,max_abs_shift=max(abs(p-q) for p,q in zip(f,g)),
                 D5_quad=h,D5_series=j,D5_rel=abs(h/j-1))
        print(x,f,abs(h/j-1),flush=True)
    (ROOT/'results/rr_master.json').write_text(json.dumps(out,indent=2))
if __name__=='__main__':run()
