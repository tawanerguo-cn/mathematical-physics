"""Exact leading spurious double logarithm, complementary-edge tree only.
Returns the density after multiplication by 2z(1-z), before the factor 3/16.
"""
from mpmath import mp

def total():
    return -mp.mpf(29)/2+16*mp.zeta(2)-31*mp.zeta(3)/2+6*mp.zeta(2)*mp.log(2)

def K(x,y,z):
    A=x+y;G=y+z
    q=y/(A*G)
    return -(1+y*y)/(A*G)*mp.log(q)-2+(2*q-1)*(A/G+G/A)

def direct(r):
    def f(t):
        D=1-r*t
        a,b,c=r*t*(1-t)/D,(1-r)*t/D,1-t
        return r*(1-r)*t*t*(1-t)**2/D**3*(K(b,a,c)+2*K(a,b,c))
    return mp.quad(f,[0,mp.mpf('.5'),1])

def primitive(a,k):
    if k==1:return mp.log(1-1/a)
    return ((1-a)**(1-k)-(-a)**(1-k))/(1-k)

def logprim(a,k,b):
    """Integral dt log(1-t/b)/(t-a)^k, t in [0,1]."""
    if k==1:
        if a==b:return mp.log(1-1/b)**2/2
        return (mp.log(1-a/b)*mp.log(1-1/a)
              + mp.polylog(2,-a/(b-a))-mp.polylog(2,(1-a)/(b-a)))
    # J_m=integral dt/((t-a)^m(t-b)).
    if a==b:J=primitive(a,k)
    else:
        J=primitive(b,1)
        for m in range(1,k):J=(J-primitive(a,m))/(b-a)
    return (J-(1-a)**(1-k)*mp.log(1-1/b))/(k-1)

def density(r):
    """Analytic evaluation by pole reduction. The final residual is real."""
    with mp.extradps(25):
        r=mp.mpf(r)
        if not 0<r<1:raise ValueError(r)
        d=1/r
        h=1+mp.j*mp.sqrt((1-r)/r)
        hc=h.conjugate()
        # First numerator is already polynomial in D=1-rt, of degree <=6.
        def A(D):
            t=(1-D)/r
            a=r*t*(1-t)
            return (r*(1-r)*t*(1-t)*
                   (-(D**2+a*a)*mp.log(r)+(2*r-1)*(D+a)**2-4*a*D))
        ans=mp.mpf(0)
        for j,c in enumerate(mp.taylor(A,0,6)):
            ans+=c*(-mp.log(1-r) if j==3 else (1-(1-r)**(j-3))/(j-3))/r
        def B(t,log):
            D=1-r*t
            H=1-2*r*t+r*t*t
            b=(1-r)*t
            j=2*r*(1-r)*t*(1-t)**2
            if log:return j*(D*D+b*b)
            return j*(-(D*D+b*b)*H*mp.log(1-r)-((D+b)**2+4*b*D)*H+2*(1-r)*(D+b)**2)
        for flag,e in ((False,2),(True,1)):
            poles=((d,4),(h,e),(hc,e))
            for a,n in poles:
                def regular(t):
                    den=r**(4+e)*mp.fprod((t-b)**m for b,m in poles if b!=a)
                    return B(t,flag)/den
                for j,c in enumerate(mp.taylor(regular,a,n-1)):
                    k=n-j
                    ans+=c*((logprim(a,k,h)+logprim(a,k,hc)) if flag else primitive(a,k))
        assert abs(mp.im(ans))<10000*mp.eps*(1+abs(ans))*max(1/r,1/(1-r))**7
        return mp.re(ans)
