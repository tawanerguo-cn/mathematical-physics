"""Independent SS soft residue from the four-quark colour dipoles."""
import numpy as np
from v20ab_kernel import born
def gauss(n,p=2):
    x,w=np.polynomial.legendre.leggauss(n)
    a=(1+x)/2
    v=a**p/(a**p+(1-a)**p)
    return v,w*p*v*(1-v)/(2*a*(1-a))
def residue(n,p=2,angle=.5):
    a,w=gauss(n,p)
    L=1/(1+np.sqrt(1-angle))
    T=a[:,None,None];X=L*a[None,:,None];u=a[None,None,:]
    Y=(1-X)/(1-X*angle)
    g=X*Y*angle
    H=T*(Y-X);R=T*(1-g)
    V=T*(1+g-2*T*g)
    s=T*T*g;D=(1-T)*(1-T*g)
    W=R*L*w[:,None,None]*w[None,:,None]*w[None,None,:]*(s/angle)**2/(1-X*angle)
    total=0
    for sign in [1,-1]:
        # Compute the small side directly when the cusp approaches either pole.
        left=(V+R)*(R+sign*H)/(R*(V+sign*H))
        right=(4*s*D/(V+R))*(R-sign*H)/(R*(V+sign*H))
        eta=(left-right)/2
        for e in [1,-1]:
            l=right if e==1 else left
            c=eta+u*l*e
            # spatial K as polar axis in the recoiling primary rest frame
            A=(V-R*c)/2;B=V-A
            C=(H-c*V*H/R)/2
            U=np.sqrt(np.maximum(s*D*(1-H**2/R**2)*l*(1-u)*(2-l*(1-u)),0))
            P=(V+sign*H)*(left*right-e*eta*u*l)/4
            root=(V+sign*H)*l*u/4
            q=sign*U/(2*(P+root))
            L0=np.log((P+root)/(2*np.sqrt(s*D)))
            # normalized D_q at azimuth cos=0,+1,-1
            h,b,d,f,_=born(D,A,B,s)
            def val(C):
                F=H-C
                return (h+(b*C*C+d*C*F+f*F*F)/(4*s))/(8*s)
            z=val(C)
            x=val(C+U);y=val(C-U)
            p0=(x+y+2*z)/4;p1=(x-y)/2;p2=(x+y-2*z)/4
            avg=p0*L0+p1*q-p2*q*q/2
            total+=np.sum(W*l*avg)
    return total
if __name__=='__main__':
    for n in [12,18,24,36,48]:print(n,residue(n),residue(n,1.5))


