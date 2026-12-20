"""CDR matching of the two orderings at the soft-collinear fraction endpoint.
Results for the homogeneous extension only, w<1, rho,tau unrestricted."""
from v14direction import Lclosed,angular
from v14mixed import root,json,np,cols
from scipy.special import roots_legendre,spence
from functools import lru_cache
from math import log,sqrt,pi
Z2=pi*pi/6;Z4=pi**4/90
@lru_cache(None)
def rule(n):
    u,w=roots_legendre(n)
    return (1+u)/2,w/2
def tail(a,c,n):
    # On the half-ray t>1, s=c*t, Fourier average of log min(1,B) over phi.
    d=sqrt(a)
    lo=(1-d)**2;hi=(1+d)**2
    if c>=hi:return 0.
    ret=0.
    if d<1 and c<lo:
        f=lambda s:log(a)*log(s/a) if s<a else .5*log(s/a)**2+log(a)*log(s/a)
        ret=f(lo)-f(c)
    low=max(c,lo)
    U,W=rule(n)
    spans=[low,a,hi] if low<a<hi else [low,hi]
    for l,h in zip(spans,spans[1:]):
        L=log(h/l)
        q=pi*U/2
        s=l*np.exp(L*np.sin(q)**2)
        p=np.sqrt(s)
        # cphi from |d-p exp(i phi)|^2=1, stable small angle
        phi=2*np.arcsin(np.sqrt(np.clip((1-(d-p)**2)/(4*d*p),0,1)))
        z=np.minimum(p,d)/np.maximum(p,d)*np.exp(1j*phi)
        arc=phi*np.log(np.maximum(s,a))-2*spence(1-z).imag
        ret+=L*(W@(np.sin(q)*np.cos(q)*arc))
    return ret
def geometry(H,I,J,n):
    a=I/H;c=J/H
    L=Lclosed(a,c)
    M=tail(a,c,n)+tail(c,a,n)-L
    l=-log(H)-5*log(1+a)
    r=-log(H)-5*log(1+c)
    # b*sum of the two orientations of the angular integral, through b^2
    return np.array([7/6,7*(l+r)/12,7*(l*l+r*r)/24+4*M-6*L])
def tsplit(z,n):
    from numpy.polynomial import Polynomial as P
    t=P([0,1]);u=1-t
    H=z*t*u;I=(1-z)*t;J=u*(1-z*t)
    cut={0.,1.}
    for d in [H-I,H-J,I-J,H+I-J,H+J-I,I+J-H,(H-I-J)**2-4*I*J]:
        for r in d.roots():
            if abs(r.imag)<1.e-8 and 1e-8<r.real<1-1e-8 and min(abs(x-r.real)for x in cut)>1.e-8:
                cut.add(float(r.real))
    a=sorted(cut)
    U,W=rule(n)
    for l,r in zip(a,a[1:]):
        for x,w in zip(U,W):
            e=x**4+(1-x)**4;t=l+(r-l)*x**4/e;k=(1-r)+(r-l)*(1-x)**4/e
            yield t,k,w*(r-l)*4*(x*(1-x))**3/e**2
def project(z,n,m):
    # Sum over measured pairs, integrating at positive fixed zz. t and 1-t computed stably.
    U,W=rule(n)
    out=np.zeros((2,3))
    for t,k,w in tsplit(z,n):
        d=(1-z)+z*k
        r=[z*t*k/d,(1-z)*t/d,k]
        wt=w*(t*k)**2/(2*d**3)
        g=[geometry(r[i],r[(i+1)%3],r[(i+2)%3],m)for i in range(3)]
        L=log(z*(1-z)*(t*k/d)**2)
        for i in range(3):
            H,A,B=r[i:]+r[:i]
            p=(2*H+A*A+B*B)/(A*B);q=(A+B)**2/(A*B)
            # FFA = 2 G_H and FAA = G_A+G_B-G_H
            G=np.array([2*g[i],g[(i+1)%3]+g[(i+2)%3]-g[i]])
            # k^3, Delta(b), measurement Jacobian, 1/(5b)
            h=np.array([Z2*p,Z2*(q+p*L),Z2*(p*L*L/2+q*L)+(7*Z4/4-1.5*Z2**2)*p])/5
            out+=wt*np.array([np.convolve(v,h)[:3] for v in G])
    return out
def shift():
    from mpmath import mp
    mp.dps=40
    rows=[]
    for b in map(mp.mpf,['.12','.31','.52']):
        # integrate on rho>1>tau and its reflection after v=tau/rho
        # quadrature at each radial ratio retains the two powers
        val=mp.quad(lambda y:8*y**7*(y**(-8*b)-y**(8*b))/(b*(1+y**8)),[0,1])
        rows.append(dict(b=float(b),value=float(val),delta=float(abs(val-(mp.pi*b/mp.sinpi(b)-1)/b**2))))
    return rows
def run():
    from v11residual import pts
    zgrid=sorted(pts('v10match'))
    out={}
    for z in zgrid:
        lo=project(z,46,46);hi=project(z,72,68)
        ref=pts('v13cs')[z]['T0']*7*Z2/30
        c=np.array([2*ref,ref])
        print(z,hi,hi[:,0]/c,np.max(abs(hi-lo)/(1+abs(hi))),flush=True)
        out[z]=dict(low=lo.tolist(),high=hi.tolist(),change=float(np.max(abs(hi-lo)/(1+abs(hi)))),leading=float(max(abs(hi[:,0]/c-1))))
    tests=[]
    for a,b in [(.42,.36),(1.,1.),(.1766968108291042,1.),(.009,.28),(3.,.2)]:
        v=angular(a,b,62,True,R=33)
        t=tail(a,b,50)+tail(b,a,50)-Lclosed(a,b)
        tests.append(dict(a=a,c=b,M=t,direct=float(v[1]),error=float(abs(v[1]-t))))
    return dict(scope='Oriented homogeneous matching projection Delta between 2-way sharp split and joint limit. Both endpoints. Not a physical addition.',variable='b=-epsilon',powers=[-2,-1,0],colors=['FFA','FAA'],points=out,geometry=tests,shift=shift())
if __name__=='__main__':
    (root/'results/v15joint_integral.json').write_text(json.dumps(run(),indent=1)+'\n')
