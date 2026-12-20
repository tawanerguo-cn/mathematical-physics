"""FAf exponential single soft term. Extract delta first, then nu, at b=0.

Each result is [delta=-1,0] x [nu=-3,-2,-1,0]. Normalization is the
Born cross section per unit z, after stripping (alpha_s/2pi)^3 CF CA Tf nf.
See derivations/v20nasoft.md for the angular integrals and Mellin subtractions.
"""
from functools import lru_cache
from pathlib import Path
import json
import math

import numpy as np
from scipy.special import spence, roots_legendre

ROOT = Path(__file__).resolve().parents[1]
Z2 = np.pi**2/6


def soft(S, i, j, k, l, u):
    """Unprojected integrated gluon factor, in lexicographic edge order."""
    A, B = i+j, k+l
    out = np.zeros((2,)+np.broadcast(S, i, j, k, l, u).shape)
    for h, a, b, c in [(S,A,B,-1), (u,u,u,-1), (i,A,u,.5),
                      (j,A,u,.5), (k,B,u,.5), (l,B,u,.5)]:
        out[0] += 2*c*np.log(h)
        out[1] += c*(np.log(h)*np.log(a*b)+.5*np.log(a/b)**2-spence(u*h/(a*b)))
    return out


def born(S, A, B, u, D1, D2, spin):
    """B_*/8. spin = (D1/(A+u)-D2/(B+u))/sqrt(u), in stable coordinates."""
    a, b = A+u, B+u
    ab = a*b
    return ((.5*(a+b)**2*(1-u/ab)+(2+u)*S+u-ab+.5*(D1**2+D2**2))/ab
            -.5*spin**2)


def combine(S, A, B, rho, H, logs, products):
    """Powers (0,1,2) of log u; all H moments include the same measure."""
    a, b, s = np.log(A), np.log(B), np.log(S)
    x, y = logs
    J = np.zeros_like(H)
    return np.array([[2*(a+b-s)*H+x+y, -2*H, J],
                     [(a*a+a*b+b*b-s*(a+b)+spence(rho)-Z2)*H
                      +.5*(a*x+b*y+products[0]+products[1]), .5*(x+y), -H]])


def pp(z, x, h):
    """x = 2E1, u = (1-x)h; d x d log h. h=0 is the Mellin face."""
    u = (1-x)*h
    d = 1-z*x
    y = (1-x)*(1-h)/d
    S, A, B = z*x*y, x*(1-z*y), y*d
    rho = u*S/(A*B)
    a, b = A+u, B+u
    H = (2/3)*x*y*((1-z)*(1/a**2+1/b**2)+2*z*(1+u)/(a*b))
    docs, prod = [], []
    for I, J, p, q in [(A,B,a,b),(B,A,b,a)]:
        # Polar projection on I; subtracting I/p-J/q before division by sqrt(u)
        # would lose the mass-face limit.
        spin = np.sqrt(u)*((p-q)+2*p*S/I)/(p*q)
        Hzz = born(S, I, J, u, I, J*(1-2*rho), spin)
        docs.append(-(5*H+Hzz)/3)
        prod.append((37/18-Z2)*H-Hzz/18)
    return combine(S,A,B,rho,H,docs,prod)*(.5*(x*y)**2/d)


def tail(x, n):
    """Sum x**k/(k*(k+n)), k>=1; -1<=x<=0."""
    small = np.abs(x)<.15
    w = np.where(small, -.2, x)
    f = ((1-w**n)*np.log1p(-w)+sum(w**k/k for k in range(1,n+1)))/(n*w**n)
    s = 0
    for k in range(18,0,-1):
        s = x*(1/(k*(k+n))+s)
    return np.where(small, s, f)


def fourier(p, q, amp, d, e, H):
    """Log and product moments for f=p+amp*cos(phi), 1-f=q-amp*cos(phi).
    d,e are sqrt(p^2-amp^2),sqrt(q^2-amp^2) computed without cancellation.
    H stores <h cos(n phi)> up to n=2 (SS) or n=4 (PS).
    """
    # Avoid 1-p cancellation when the interval collapses close to one.
    p, q = np.hypot(d,amp), np.hypot(e,amp)
    r, s = -amp/(p+d), amp/(q+e)
    a, b = np.log((p+d)/2), np.log((q+e)/2)
    x = r*s
    L = (a+b)*H[0]
    T = (a*b+2*spence(1-x))*H[0]
    for n in range(1,len(H)):
        v = r**n+s**n
        L -= 2*H[n]*v/n
        f = -(a*s**n+b*r**n)/n + v*tail(x,n)
        for k in range(1,n):
            f += r**k*s**(n-k)/(k*(n-k))
        T += 2*H[n]*f
    return L, T


def circle(S,A,B,rho,coef,fs):
    """Power polynomial in cos(phi) -> Fourier moments; no azimuthal quadrature."""
    H = []
    for n in range(len(coef)):
        H.append(sum(math.comb(k,(k-n)//2)*coef[k]/2**k
                     for k in range(n,len(coef),2)))
    a, b = zip(*(fourier(*f,H) for f in fs))
    return combine(S,A,B,rho,H[0],a,b)


def h_poly(S, A, B, u, x, y, r, s, l, m):
    # D1=x+y*cos, D2=r+s*cos, spin=l+m*cos
    k = 1/((A+u)*(B+u))
    return (born(S,A,B,u,x,r,l), (x*y+r*s)*k-l*m, .5*((y*y+s*s)*k-m*m))


def ps(z, q, h, t, raw=False):
    """q=e w/(e w+z v), h=e w+z v. Density for dq d log h dt.
    h=0 gives the exact mass face."""
    e = 1-z
    w, v = np.minimum(q*h/e,np.nextafter(1.,0.)), np.minimum((1-q)*h/z,np.nextafter(1.,0.))
    U = q*(1-q)/(e*z)
    g = U*h*h
    H = (2*q-1)*h
    A = w+z*(1-w)*(1-v)
    B = (1-w)*(e+z*v)
    C = (1-v)*(z+e*w)
    D = (1-t)+t*B
    R = (1-t)+t*(1-g)
    S = (1-t)*R
    x = S/D
    beta = (B*(1-t*t*g)+(1-t)**2*g)/D
    I, J, u = t*x*A, t*beta, t*t*g
    rho = g*D/(A*beta)
    Y = U*(z*(1+g)+(1-2*z)*A)
    Z = 2*U*np.sqrt(z*e*B*C)
    # y = t*(Y+Z*cos). Keep independent positive-branch roots of
    # f_i and 1-f_i, to avoid subtracting nearly equal squares.
    p = z*Y/A
    d = z*U*h/A
    k = A*(2*q-1)+z*U*h
    f1 = p, 1-p, z*Z/A, d, abs(k)/A
    r = ((1-z*x)*Y-g*t)/beta
    V = (1-z*x)*Z/beta
    l = -k*h*t*t+2*A*e*t-e
    m = -e*(2*q-1)+(2*q-1)*H+e*U*h*(1-H)
    m = m + z*U*h*t*(g*t-2*(B+g))
    f2 = r, 1-r, V, U*h*abs(l)/(D*beta), abs(m)/(D*beta)
    t0 = 2*(x*(1-2*q)/np.sqrt(U)-t*np.sqrt(g))/(t*(x*A+t*g)*(beta+t*g))
    t1 = (1+g)*np.sqrt(g)/((x*A+t*g)*(beta+t*g))
    c = h_poly(S,I,J,u,I*(2*p-1),2*I*f1[2],J*(2*r-1),2*J*V,
               t0*Y+t1, t0*Z)
    coef = [c[0]*Y*Y, c[1]*Y*Y+2*c[0]*Y*Z, c[2]*Y*Y+2*c[1]*Y*Z+c[0]*Z*Z,
            2*c[2]*Y*Z+c[1]*Z*Z, c[2]*Z*Z]
    weight = 2*t*t*(1-g)*S*S/(q*(1-q)*D**3)
    if raw:
        return S,I,J,u,coef,[f1,f2],weight
    return circle(S,I,J,rho,coef,[f1,f2])*weight


def ss(z, X, t, r, raw=False):
    """Density for dX dt dr on X<1/(1+sqrt(1-z)), r<1/2."""
    D = 1-z*X
    Y = (1-X)/D
    g = z*X*Y
    d, s, R = 1-g, 1-t, 1-t*g
    u, S = t*t*g, s*R
    A, B = g*s+d*r, g*s+d*(1-r)
    c = (X-Y)/d
    h = 2*np.sqrt((1-z)*X*Y)/d
    N1, N2 = r*(R+g*s)-g*s, (1-r)*(R+g*s)-g*s
    V = 2*np.sqrt(g*S*r*(1-r))*h
    fs = []
    for a, b, sig in [(A,N1,1),(B,N2,-1)]:
        p = (1+c*b/a)/2
        fs.append((p,1-p,sig*V/(2*a),abs(c+b/a)/2,abs(c-b/a)/2))
    k = t*(g+d*r)*(g+d*(1-r))
    l = np.sqrt(g)*(2*r-1)*(s+R)*c/k
    m = (1+g)*2*np.sqrt(S*r*(1-r))*h/k
    coef = h_poly(S,t*A,t*B,u,t*c*N1,t*V,t*c*N2,-t*V,l,m)
    weight = 2*t**3*X*Y*d/(D*z)
    if raw:
        return S,t*A,t*B,u,coef,fs,weight
    p = circle(S,t*A,t*B,g*S/(A*B),coef,fs)
    return value(p,np.log(u))*weight


def value(p, L):
    return p[:,0]+L*(p[:,1]+L*p[:,2])


def moments(c, L):
    """Finite and negative powers of the endpoint, with L=log(u_max)."""
    x,y,z = c[:,0], c[:,1], c[:,2]
    return np.stack([2*z,-y,x,x*L+y*L**2/2+z*L**3/3],axis=1)


@lru_cache(None)
def grid(n, degree=2):
    """Algebraic endpoint grading x -> x^degree/(x^degree+(1-x)^degree)."""
    x, w = roots_legendre(n)
    x, w = (x+1)/2, w/2
    d = x**degree+(1-x)**degree
    return x**degree/d, w*degree*(x*(1-x))**(degree-1)/d**2


def intervals(breaks,n,degree):
    x, w = grid(n, degree)
    cuts = np.sort(np.stack(np.broadcast_arrays(*breaks),axis=-1),axis=-1)
    h = np.diff(cuts,axis=-1)
    a = cuts[...,:-1]
    ok = h>0
    return ok, a[ok,None]+h[ok,None]*x, h[ok,None]*w


def repeat(a, ok):
    return np.broadcast_to(np.asarray(a)[...,None],ok.shape)[ok,None]


def total(f, weight):
    t = f*weight
    return np.sum(t,axis=tuple(range(t.ndim-weight.ndim,t.ndim)),dtype=np.longdouble)


def integral_pp(z,n,degree=2):
    x, w = grid(n,degree)
    L = np.log(1-x)
    base = pp(z,x,0.)
    out = total(moments(base,L),w)
    h = x[:,None]
    diff = pp(z,x,h)-base[:,:,None,:]
    out[:,3] += total(value(diff,L+np.log(h)),w*w[:,None]/h)
    return out


def integral_ss(z,n,degree=2):
    out = np.zeros((2,4),dtype=np.longdouble)
    k = 1/(1+np.sqrt(1-z))
    x, w = grid(n,degree)
    X = k*x[:,None]
    Y = (1-X)/(1-z*X)
    g = z*X*Y
    d, s, R = 1-g, 1-x, 1-x*g
    co = (X-Y)/d
    # r where N1/A=+-cos(theta), and the reflected roots for N2/B.
    cuts = [0.,.5]
    for c in [co,-co]:
        p = g*s*(1+c)/(R+g*s-d*c)
        cuts += [np.clip(p,0,.5),np.clip(1-p,0,.5)]
    ok, r, j = intervals(cuts,n,degree)
    a,b = repeat(X,ok),repeat(x,ok)
    out[:,3] = total(ss(z,a,b,r),repeat(k*w[:,None]*w,ok)*j)
    return out


def radial_breaks(z,q,limit):
    # Nonsmoothness at f1=1, and when a moving f2 root enters/leaves [0,1].
    e = 1-z
    r = 2*q-1
    U = q*(1-q)/(z*e)
    a = np.where(r<0,z,e)
    b = r*r+a*U
    h = 2*a*abs(r)/(b+np.sqrt(np.maximum(0,b*b-4*a*a*r*r*U)))
    out = [0., np.minimum(h,limit),limit]
    if z!=.5:
        out.extend([np.clip((1-2*z)/r,0,limit), np.clip(r/((1-2*z)*U),0,limit)])
    return out


def ps_block(z,q,dq,n,degree):
    e = 1-z
    limit = np.minimum(e/q,z/(1-q))
    U = q*(1-q)/(z*e)
    t, dt = grid(n,degree)
    H = ps(z,q[:,None],0.,t)
    L = np.log(U[:,None]*(limit[:,None]*t)**2)
    out = total(moments(H,L),.5*dq[:,None]*dt)
    ok, h, j = intervals(radial_breaks(z,q,limit),n,degree)
    q, dq = repeat(q,ok),repeat(dq,ok)*j/h
    w, v = np.minimum(q*h/e,np.nextafter(1.,0.)),np.minimum((1-q)*h/z,np.nextafter(1.,0.))
    g = w*v
    A = w+z*(1-w)*(1-v)
    B = (1-w)*(e+z*v)
    C = (1-v)*(z+e*w)
    lo = e/(e*A+np.sqrt(e*z*B*C))
    # z(B+g-gt)^2=eBC. Use the rationalized numerator near h=0.
    hi = h*(-e*(2*q-1)+(2*q-1)**2*h+e*q*(1-q)*h/(e*z)*(1-(2*q-1)*h))
    hi /= g*(z*(B+g)+np.sqrt(e*z*B*C))
    ok, t, j = intervals([0.,np.minimum(1,lo),np.clip(hi,0,1),1.],n,degree)
    t = np.minimum(t,np.nextafter(1.,0.))  # last ulp of a narrow final interval
    q,h,dq,g = (repeat(u,ok) for u in (q,h,dq,g))
    delta = ps(z,q,h,t)-ps(z,q,0.,t)
    out[:,3] += total(value(delta,np.log(t*t*g)),dq*j)
    return out


def integral_ps(z,n,degree=2):
    out = np.zeros((2,4),dtype=np.longdouble)
    cuts = sorted(set([0.,1-z,.5,1.]))
    q,dq = grid(n,degree)
    batch = max(1,12000//n**2)
    for a,b in zip(cuts,cuts[1:]):
        for i in range(0,n,batch):
            s = slice(i,i+batch)
            out += ps_block(z,a+(b-a)*q[s],(b-a)*dq[s],n,degree)
    return out


def evaluate(z,n=36,degree=4):
    if not 0<z<1 or n<2 or degree<1:
        raise ValueError((z,n,degree))
    with np.errstate(invalid="raise",divide="raise"):
        out = {k:np.asarray(f(z,n,degree),float) for k,f in
               zip(("PP","PS","SS"),(integral_pp,integral_ps,integral_ss))}
    out["sum"] = sum(out.values())
    return {k:v.tolist() for k,v in out.items()}


def archive():
    info = dict(channel="FAf",counterterm="S",delta=[-1,0],nu=[-3,-2,-1,0],
                order="delta then nu", normalization="Born, a=alpha_s/(2*pi), dz",
                z=.5, samples=[])
    for n,d in [(36,3),(44,4),(50,4)]:
        info["samples"].append(dict(n=n,degree=d,values=evaluate(.5,n,d)))
    v,w = [x["values"] for x in info["samples"][-2:]]
    info["last_absolute_change"] = {k:np.abs(np.subtract(v[k],w[k])).tolist() for k in v}
    info["estimate"] = "last sample, no certified error"
    (ROOT/"results/v20nasoft.json").write_text(json.dumps(info,indent=2)+"\n",encoding="utf-8")
    return w


if __name__=="__main__":
    import argparse
    p = argparse.ArgumentParser()
    p.add_argument("z", nargs="?", type=float, default=.5)
    p.add_argument("-n", type=int, default=36)
    p.add_argument("--degree", type=int, default=4)
    p.add_argument("--archive", action="store_true",help="rebuild the half-angle table")
    args = p.parse_args()
    print(json.dumps(archive() if args.archive else evaluate(args.z,args.n,args.degree),indent=2))
