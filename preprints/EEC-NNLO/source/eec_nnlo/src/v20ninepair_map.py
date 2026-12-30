"""A two-endpoint energy substitution for the unchanged v20np5b integrand."""
from v20np5b import pivot,fresh,point,radii
from v20np5b_run import terms
import numpy as np

def scales(z,tag):
    if tag=='main':return (.86,1.15,1.)
    if tag=='other':return (.56,1.55,1.)
    raise KeyError(tag)

def energy(t,L,R):
    """Returns v and dlog(v)/dlog(t), both positive, 0<t,v<1."""
    H=(L+R)*t
    # Decreasing exp prevents overflow in A/(A+B) when v is close to 1.

    a=-np.expm1(-H)
    b=np.exp(L-H)*(-np.expm1((L+R)*(t-1)))
    v=a/(a+b)
    d=H*(b+np.exp(-R)*a)/((a+b)*a)
    return v,d

def share(w,z):
    """Uniformize d a / (1-z+z a), invariant under exchanging detectors at the corner."""
    D=-np.log1p(-z)
    return np.expm1(D*w)/np.expm1(D),D*np.exp(D*w)/np.expm1(D)

def qwarp(u,z,p):
    """Pull the same share map back through the Qpair power proposal."""
    t=u[:,2]
    a=t**p;b=(1-t)**p
    w=a/(a+b);v=b/(a+b)
    s,ds=share(w,z)
    sb=-np.expm1(np.log1p(-z)*v)/z
    p1=s**(1/p);p2=sb**(1/p)
    new=p1/(p1+p2);other=p2/(p1+p2)
    jac=new*other*w*v*ds/(t*(1-t)*s*sb)
    out=u.copy();out[:,2]=new
    return out,jac

def geometry(u,z,par,orient,scale,bias=0.):
    """Use the same soft-adapted radii, pole transport and chart partition."""
    powers,spread,profile,depth=par
    x=pivot(u,powers=powers,orientation=orient,options=fresh,spread=0,profile=profile)
    a=x[:,12]
    _,inv=radii(u[:,3:5],a,powers,profile)
    left,right,*amap=scale
    if amap:
        if amap!=[1.]:raise ValueError('unsupported detector map')
        a,da=share(a,z)
        x[:,12]=a
        x[:,-1]*=da
    L=-spread*np.log(a*(1-a))[:,None]-left*np.log(z)
    R=-right*np.log1p(-z)
    v,J=energy(x[:,6:8],L,R)
    x[:,6:8]=v
    x[:,-1]*=J.prod(1)
    if depth:
        b=v/(1-v)
        b=np.c_[b,b.sum(1)]
        delta=np.min(abs(z-b/(1+b)),axis=1)
        extra=np.minimum(np.min(v,axis=1),np.maximum(delta,1.e-12))
        S=(a*(1-a))**profile*extra**depth
        S=S[:,None]
        if bias:
            # When two large spectators belong to the same triple cluster,
            # resolve its common scale in t. In the disjoint chart each
            # spectator rescales just its own radius.
            compact=(1-v)**bias
            joint=(x[:,0]!=0)
            compact[joint,0]*=compact[joint,1]
            compact[joint,1]=1.
            S=S*compact
        F=np.log1p(1/S)
        w=u[:,3:5];p=np.array(powers[2:4])
        x[:,8:10]=2*(S*np.expm1(w*F))**p
        n=-np.expm1(-F*w)/(F*p)
        x[:,-1]*=(inv/n).prod(1);inv=n
    return x,inv

def sample(u,z,color,mode,par,orient,spin,tol,ref,scale,bias=0.):
    x,inv=geometry(u,z,par,orient,scale,bias)
    y=point(x,z=z,full=True,spin=spin,tol=tol,mode=mode,power=0,color=color)
    v=terms(x,y,inv[:,0],inv[:,1],ref)
    q=v[:,[9,11,10]]-v[:,4:6].sum(1)[:,None]
    return np.c_[q,v[:,2:4]-v[:,4:6],v[:,4:9],v[:,0]],x,y
