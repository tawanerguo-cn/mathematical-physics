"""D-dimensional collinear removal from the unobserved recoil sphere at fixed x,y,rho,z.
Returns the angular integral of H(-g), without energy or s prefactors.
"""
from abrr_recoil import kin,kernel,mean_inverse
from abrr_angles import density, ROOT
import numpy as np
from scipy.special import roots_legendre
import json

def born(A,B,s,W,D):
    d=D-2
    return d*(2*d*(A+B)**2*(A*B-s)/(A*B)**2 + 8*(((1+s)*W+s)/(A*B)-1))
def coeff(a,z,D=4,pg=False):
    x,y,_,m,_,A,B,_,_,_,_=kin(a,z)
    rho=a[:,2]
    s=m*(1-rho)
    def col(x,y,quark_c):
        t=rho*m/(1-z*x)
        r=(t if quark_c else y)/(y+t)
        split=(1+r*r)/(1-r)-(4-D)/2*(1-r)
        return 2*split*born(1-x,1-y-t,s,z*x*(y+t),D)
    return (np.zeros_like(x) if pg else col(y,x,False)),col(x,y,pg)
def residue(a,z,D=4,pg=False):
    x,y,_,m,_,A,B,_,_,_,_=kin(a,z)
    U,V=coeff(a,z,D,pg)
    return (U/A+V/B)/a[:,2]

def sub(a,z,D=4,pg=False):
    x,y,_,m,_,A,B,Z,u,h,width=kin(a,z)
    U,V=coeff(a,z,D,pg)
    delta=(a[:,2]*B*(a[:,3]-Z)/h)**2
    inv=mean_inverse(h,delta,D)
    return kernel(a,z,D,pg)-U/u-V*inv

def integrate(p,z,D=4,pg=False,n=48,bare=False):
    if bare and D<=4:raise ValueError('collinear divergent for D <= 4')
    a=np.r_[p,.5].reshape(1,4)
    Z=kin(a,z)[7][0]
    x,w=roots_legendre(n)
    x=(1+x)/2;w=w/2
    # Split the integration at t=Z, and ease endpoint powers by a quadratic map.
    y=x**4*(5-4*x) if bare else x*x*(3-2*x)
    u=np.r_[Z*y,Z+(1-Z)*y]
    weights=np.r_[Z*w,(1-Z)*w]*np.tile((20*x**3 if bare else 6*x)*(1-x),2)*density(u,D)
    b=np.repeat(a,len(u),axis=0)
    b[:,3]=u
    fn=kernel if bare else sub
    value=weights@fn(b,z,D,pg)
    if bare:return value
    R=residue(a,z,D,pg)[0]
    if D>4:return value+(2+2/(D-4))*R
    if D!=4:raise ValueError
    # Analytically differentiate the cubic polynomial R(D) at D=4.
    dR=residue(a,z,4+1j,pg)[0].imag
    dR=(8*dR-residue(a,z,4+2j,pg)[0].imag)/6
    return np.array([-R,value+2*(R+dR)])

def checks():
    ans=[]
    for p,z in [([.45,.53,.88],.14),([.37,.84,.24],.44),([.42,.47,.62],.88)]:
        for pg in [False,True]:
            s1=integrate(p,z,4,pg,32)
            s2=integrate(p,z,4,pg,64)
            d=5.35
            a=integrate(p,z,d,pg,72,True)
            b=integrate(p,z,d,pg,72)
            delta=abs(a/b-1)
            error=max(abs((s1-s2)/s2))
            def reduced(t):return integrate(p,z,4+2*t,pg,78)+s2[0]/t
            ext=2*reduced(2.**-17)-reduced(2.**-16)
            ext_error=abs(ext/s2[1]-1)
            print(p,z,pg,delta,s2,error,ext_error)
            assert delta<1.e-7 and error<2e-8 and ext_error<2e-7
            ans.append(dict(x_y0_rho=p,z=z,pg=pg,pole_finite=s2.tolist(),quad_relative=error,
                            bare_D535=a,sub_D535=b,relative_D535=delta,extrapolated=ext,finite_error=ext_error))
    (ROOT/'results/abrr_strip.json').write_text(json.dumps(ans,indent=2)+'\n')
if __name__=='__main__':checks()
