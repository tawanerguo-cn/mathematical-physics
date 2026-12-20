"""Independent checks of the finite soft-axis mismatch, including raw EERAD3 calls."""
import ctypes as ct
import json
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import roots_legendre,spence,expit
from scipy.interpolate import CubicSpline
from scipy.stats import qmc
from v7rv import density,ROOT,ANG,run
from lo import stripped

def hmap(t,X):
    u=t*X;v=(1-t)*X;b=1-t
    r=np.sqrt(1+4*t*b*u*v/(1-X))
    a=.5*(1+r+v*(1+r-2*b)/(1-v))
    c=.5*(1-r+u*(1-r-2*b)/(1-u))
    return a*t+c*(1-t)

def special(h,low=None):
    h=np.minimum(h,1-h)
    r=h/(1-h)
    base=r/(4+r*r)
    if low is None:low=h<.2
    return -2*(1+r)**2*(base+np.where(low,1/(1-r)+r/(.25+r*r),0))

def hard():
    # Directly integrate the original triangular variables u,v. Split the jump.
    df=quad(lambda t:2*special(t)*density(t),0,.5,points=[.2],epsabs=1.e-12,epsrel=1.e-12)[0]
    val=[]
    for N in (48,96,192):
        x,w=roots_legendre(N)
        s=(x+1)/2
        X=1-s**2
        answers=[]
        for z in X:
            c=brentq(lambda t:hmap(t,z)-.2,.01,.4,xtol=3.e-16)
            total=0
            for a,b,low in [(0,c,True),(c,.5,False)]:
                h=hmap(a+(b-a)*s,z)
                total+=(b-a)*(w@special(h,low))
            answers.append((total+2*np.log(25/9))/z)
        val.append(float((w*s)@answers))
    return dict(density_integral=quad(lambda t:2*density(t),0,.5)[0],
                angular_uniform=-2*np.log(25/9),angular_correction=df,
                direct_48_96_192=val)

def raw():
    """Use pmap5to4to3 and sant exactly as linked into v6ab. No .so edit."""
    lib=ct.CDLL(str(ROOT/'build/v6ab/k5_10.so'))
    def common(name,shape):
        return np.frombuffer((ct.c_longdouble*int(np.prod(shape))).in_dll(lib,name+'_'),
                             dtype=np.longdouble).reshape(shape)
    mom=common('pmom',(5,4))
    y=common('yij5',(5,5))
    mp=common('mapmomenta',(12,4))
    lib.sant_.restype=lib.softfinite_.restype=ct.c_longdouble
    def args(*idx):return [ct.byref(ct.c_int(i)) for i in idx]
    def E(i,j):return lib.sant_(*args(i,2,j))
    # Cluster H=1/2, hard radiator invariant H/9, L perpendicular to radiator plane.
    k=1/9
    I=np.array([0.,0.,1.,1.])/6
    K=np.array([0.,0.,-1.,1.])/6
    G=np.array([4/3,0.,0.,4/3])
    L=np.array([0.,.3,0.,.3])
    checked=[]
    for t,X in [(.35,.8),(.042,.55),(.79,.9),(.13,.35)]:
        u=X*t;v=X*(1-t);b=1-t
        r=np.sqrt(1+4*t*b*u*v/(1-X))
        a=.5*(1+r+v*(1+r-2*b)/(1-v))
        c=.5*(1-r+u*(1-r-2*b)/(1-u))
        h=hmap(t,X)
        si=b*u+c*(1-X)
        values=[]
        for phi in np.arange(256)*np.pi/128:
            perp=np.sqrt(k*h*(1-h))*X*np.array([np.cos(phi),np.sin(phi),0.,0.])
            j=X*((1-h)*I+h*K)+perp
            i=(1-v-si)*I+si*K-perp*((b-c)/(a-c))
            mom[:]=np.array([i,j,G,I+K-i-j,L])/np.sqrt(2)
            p=mom[:,:3]
            y[:]=2*(np.outer(mom[:,3],mom[:,3])-p@p.T)
            lib.pmap5to4to3_(*args(1,2,3,4,5,1,3,2))
            v5=(E(21,22)-E(11,13))-(E(23,22)-E(23,13))-(E(21,23)-E(11,23))
            values.append(k*X*X/4*v5)
        v4=lib.softfinite_(*args(11,13,23,21,22))
        x=9/25
        want=np.log(k/2)*np.log(x)+spence(x)+np.log(x)**2/2
        axis=mp[5]*np.sqrt(2.)
        actual=2*(axis[3]*j[3]-axis[:3]@j[:3])/(X*k)
        checked.append(dict(t=t,X=X,h=h,raw_h=float(actual),raw_B=float(np.mean(values)),
                            expect_B=float(special(h)),raw_softfinite=v4,expect_softfinite=want))
    return checked

def direct_w(n=280):
    # Closed primitive in p for I0. Remaining H quadrature, independent of v7rv.table.
    H,w=roots_legendre(n)
    H=(H+1)*.5;w=2*w*H**3;H=H**4
    l=np.linspace(-54.,54.,2401)
    z=expit(l)[:,None]
    p=1-H
    a=np.log1p(p*z/H)/z
    b=np.log1p(p*expit(-l)[:,None]/H)+np.log(H)
    b=np.where(z<.5,np.log1p(-p*np.minimum(z,.5)),b)/z
    D=-2*H*p/(1+H)*a-(2*H+2)-p*z-4*(H**2+1)/(1+H)/p*b
    E=2*H*p/(1+H)*b-4+p*z+4*(H**2+1)/(1+H)/p*a
    A=2*H*(1+H)/p*(a-b)-4*H
    return CubicSpline(l,np.array([D@w,E@w,A@w]).T)

def direct_mc(x,w):
    # Explicit first energy X and triangle t. No angular density or azimuth importance map.
    U,V,P,Q,R=x.T
    X=1-U*U;t=.5*V*V
    k=P*P
    y=np.sin(.5*np.pi*Q)**2
    u=(1-k)*y;v=(1-k)*(1-y);b=1-y
    r=np.sqrt(1+4*y*b*u*v/k)
    a=(1+r-2*b*v)/(2*(1-v))
    c=(1-r-2*b*u)/(2*(1-u))
    m1=b*u+c*k;m2=a*k+b*v
    D=2*k/u/v+(k*v+v*v)/u+u*k/v+2.5+v/2
    A=2*k/u/v+u/v+v/u
    z=np.cos(.5*np.pi*R)
    def L(t):
        q=1-t; r=t*q
        d=2*np.sqrt(u*v*r)*z
        Y=m1*q+m2*t
        G=k+u*q+v*t-Y
        def term(delta):
            M=Y-b*delta;N=G-y*delta
            l=np.log(M/N)
            if np.max(abs(l))>54:raise ArithmeticError('CDF tail')
            p,u,v=w(l).T
            t,q,r=w(-l).T
            return np.array([b*p+y*q,b*v+y*r])/(M+N)
        return (term(-d)-term(d))*(d/(2*r))
    H=hmap(t,X)
    a1=(L(H)+L(1-H)-L(t)-L(1-t))/2
    return -np.array([D,A])*a1*(4*U*V/X)*(2*P)*(1-k)*(np.pi*.5*np.sin(np.pi*Q))

def cross():
    w=direct_w()
    rows=[]
    for seed in range(7100,7116):
        gen=qmc.Sobol(5,seed=seed,bits=52)
        mean=np.mean([direct_mc(gen.random(32768),w).mean(1) for _ in range(4)],axis=0)
        rows.append(mean)
    x=np.asarray(rows)
    vals=np.column_stack((x,(2*x[:,0]-x[:,1])/8,-x[:,1]/4))
    return dict(first_seed=7100,power=17,replicas=vals.tolist(),mean=vals.mean(0).tolist(),
                se=(vals.std(0,ddof=1)/np.sqrt(len(rows))).tolist())

def all_checks():
    result=json.loads((ROOT/'results/v7rv.json').read_text())
    tree=np.asarray(result['tree'])
    f=np.array(list(map(float,map(stripped,ANG))))
    er=float(np.max(abs(tree[:,-9:]/f-1)))
    test=run(19,7350,2,24,6,52)
    delta=[[np.subtract(v[k],w[k]).tolist() for k in ('d','a')]
           for v,w in zip(test['replicas'],result['replicas'])]
    out=dict(hard=hard(),fortran=raw(),tree_most_relative=er,tree_I0_residual=(tree[:,0]-4*np.pi**2/3+11).tolist(),
             coarse_grid_minus_main_7350_7351=delta,direct_mc=cross())
    print(out['hard'],out['fortran'],out['direct_mc']['mean'],out['direct_mc']['se'])
    return out
if __name__=='__main__':
    out=all_checks()
    (ROOT/'results/v7rv_verify.json').write_text(json.dumps(out,indent=1,allow_nan=False)+'\n')
