"""Bare PP sector at all angles. Exact angular integration and a Gauss moment recurrence."""
from pathlib import Path
import json,mpmath as mp
ROOT=Path(__file__).resolve().parents[1]
def seed(k,e,full=False):
    # M_(c-1), transformed 3F2(1). Exact truncated Taylor polynomial suffices at order 2.
    b=4-2*e;c=b-k*e
    if full:
        U=mp.hyp3f2(c-1,c-1,-k*e,c,2*c-3,1)
    else:
        r0=mp.mpf(245)/12-2*mp.pi**2
        r1=mp.mpf(815)/16-11*mp.pi**2/3-12*mp.zeta(3)
        r2=-mp.mpf(1175)/48+41*mp.pi**2/6-36*mp.zeta(3)
        U=1-k*e*(r0+e*(2*r1+(2+k)*r2))
    return mp.beta(c-1,c-2)*U
def primitive(c,b,z,n):
    # Integral from 0 to z of 2F1(c-2,c-1;c+b-2;s)/(1-s)
    term=part=mp.mpf(1)
    power=out=z
    for i in range(n):
        term*=((i+c-2)*(i+c-1))/((i+b+c-2)*(i+1))
        part+=term
        power*=z
        out+=power*part/(i+2)
    return out
def smooth(z,k,e,n,full=False,base=None):
    """(-k eps) times four-body PP with (s34)^(-(k-1) eps), up to O(eps^3) unless full."""
    t=1-z;h=1-e;b=4-2*e;c=b-k*e
    def beta_moment(a,B):return mp.beta(a,B)*mp.hyp2f1(c,a,a+B,z)
    C=mp.beta(c-1,b-1)*(c-1)/(c-2)
    H=mp.hyp2f1(c-2,c-1,c+b-2,z)
    dH=(c-2)*(c-1)/(c+b-2)*mp.hyp2f1(c-1,c,c+b-1,z)
    R=C*H/t
    dR=C*(dH+H/t)/t
    Mplus=dR/(c-1)
    M=R+z*Mplus
    Mminus=(seed(k,e,full) if base is None else base)+z*(M+R)+(c-2)*C*primitive(c,b,z,n)
    B0=beta_moment(c,b)
    B1=beta_moment(c-1,b)
    B2=beta_moment(c-2,b)
    V=h/t*(B2-2*z*B1+z*z*B0)+2*z*B1
    W=h*t*((2-c)*M+(b-1)*Mplus+(c-1)*beta_moment(c,b-1))
    U=2*(z*z/t-e)*(Mminus-M)+2*(z+e*z-z*z/t)*(M-Mplus)
    P=(mp.exp(2*mp.euler*e)/mp.gamma(2*h)*h/(2*h+1)*(z*t)**(-e)*t**(-k*e)
       *mp.gamma(b)*mp.gamma(1-k*e)/mp.gamma(c))
    return P*(V+W+U)
def pp(z,extra=12):
    z=mp.mpf(z)
    if not 0<z<1:raise ValueError('0<z<1')
    with mp.extradps(extra):
        # Cauchy product tail and two parameter derivatives are exponentially small in n
        n=int(mp.ceil((mp.mp.dps+16)*mp.log(10)/(-mp.log(z))))
        D,R=[mp.taylor(lambda e:smooth(z,k,e,n),mp.mpf(0),2) for k in (1,2)]
        b=mp.mpf(2)/3; c=mp.mpf(5)/3; d=mp.mpf(28)/9-7*mp.zeta(2)/2
        V=[b*R[0],b*(R[1]+c*R[0]),b*(R[2]+c*R[1]+d*R[0])]
    return tuple(+x for x in [-v for v in D]+V)
if __name__=='__main__':
    mp.mp.dps=34
    for z in ('0.01','0.5','0.99'):
        print(z,mp.nstr(pp(z),20),flush=True)
