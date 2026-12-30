"""Integrated two-recoil Mellin master with endpoint-log and mass-power insertions.

K_p(i+nu,j) = ∫ dx dy (xy)^3 W^j m^(i+nu-1)/(1-x)^p,
W=zxy, m=1-x-y+W, future-lobe domain.
All outputs use flint.arb enclosures. No finite differencing in the exponent.
"""
from flint import arb,arb_series,ctx
from math import factorial

def gauss_seed(z,a,c,H,lower,rho,dps,derivative=False,eta=0):
    """2F1(a,a;c;z), and optionally sum(n+eta)*T_n with Cauchy majorants.
    |a|<=H, Re(c)>=lower for |nu|<=rho, eta=nu or zero.
    """
    e=arb(10)**(-dps)
    f=arb_series([1]);s=f
    d=f*eta
    m=arb(1)
    for n in range(250000):
        if n>=12 and n%16==0:
            # H>=1; n>=1; 0<lower. Uniform ratio for all indices >=n.
            q=z*(1+H/n)**2
            if q<1:
                v=m*q/(1-q)
                w=v*(n+rho+1/(1-q))
                if w<e:
                    def inflate(s,b):
                        return s+arb_series([arb(0,b/rho**k) for k in range(ctx.cap)])
                    return (inflate(s,v),inflate(d,w)) if derivative else inflate(s,v)
        f=f*(n+a)**2*z/((n+1)*(n+c))
        s=s+f
        if derivative:d=d+(n+1+eta)*f
        m=m*z*(n+H)**2/((n+1)*(n+lower))
    raise ArithmeticError('Gauss seed cap')

def gauss_array(z,nu,a,N,dps):
    """F[k]=2F1(a,a;2a+nu+k;z), k=-2..N."""
    rho=arb(1)/8
    c=2*a+nu
    e=1-z
    F={}
    def down(j):
        v=c+j
        F[j-1]=(v*(v-1-(2*v-2*a-1)*z)*F[j]+z*(v-a)**2*F[j+1])/(v*(v-1)*e)
    if z<.5:
        for j in [N,N+1]:
            F[j]=gauss_seed(z,a,c+j,4+2*rho,8+j-5*rho,rho,dps)
        for j in range(N,-2,-1):down(j)
        return F
    # Frobenius connection at 1-z. The two gamma poles cancel analytically.
    u,du=gauss_seed(e,a,1-nu,4+2*rho,1-rho,rho,dps,True)
    v,dv=gauss_seed(e,a+nu,1+nu,4+3*rho,1-rho,rho,dps,True,nu)
    P=c.gamma()*(1+nu).gamma()/(a+nu).gamma()**2
    Q=c.gamma()*(1-nu).gamma()*(nu*e.log()).exp()/a.gamma()**2
    def remove_pole(y):
        if not y[0].contains(0):raise ArithmeticError('uncancelled connection pole')
        return arb_series([y[i] for i in range(1,5)],prec=4)
    F[0]=remove_pole(P*u-Q*v)
    F[-1]=F[0]-remove_pole(P*du-Q*dv)*z/(e*(c-1))
    down(-1)
    for j in range(N):
        v=c+j
        F[j+1]=v*((v-1)*e*F[j-1]-(v-1-(2*v-2*a-1)*z)*F[j])/(z*(v-a)**2)
    return F

def dictionary(z,N,dps,P=(0,1,2)):
    """Coefficient rows [nu^r j^a] of nu*K_p(i+nu,j), r+a<=3."""
    cap=ctx.cap
    try:
        ctx.cap=5
        slope={}
        nu=arb_series([0,1])
        for s in [0,1,-1,2]:
            a=4+s*nu
            F=gauss_array(z,nu,a,N,dps)
            for p in P:
                pref=(s*nu*z.log()).exp()*a.gamma()**2*(1+nu).gamma()*(a+nu-p).gamma()/((2*a+nu-p).gamma()*(a+nu).gamma())
                for i in range(N+1):
                    slope[p,i,s]=pref*F[i-p]
                    pref=pref*(nu+i)*(a+nu+i-p)/((2*a+nu+i-p)*(a+nu+i))
        def project(p,i):
            a,b,c,d=[slope[p,i,s] for s in [0,1,-1,2]]
            x=(b-c)/2
            y=(b+c)/2-a
            t=(d-a-2*x-4*y)/6
            vec=[a,x-t,y,t]
            return {(n,k):vec[k][n+k] for k in range(4) for n in range(4-k)}
        return {p:[project(p,i) for i in range(N+1)] for p in P}
    finally:ctx.cap=cap

def logmoment(entry,dm,dw,power=0):
    """[nu^power] ∫ m^{nu-1+i} ... log(m)^dm log(W)^dw."""
    falling=1
    for j in range(dm):falling*=power+dm-j
    if power+dm+1<0 or falling==0:return arb(0)
    return factorial(dw)*falling*entry[power+dm+1,dw]

def direct(z,p,H,j):
    a=4+j
    return z**j*a.gamma()**2*H.gamma()*(a+H-p).gamma()/((2*a+H-p).gamma()*(a+H).gamma())*z.hypgeom_2f1(a,a,2*a+H-p)
