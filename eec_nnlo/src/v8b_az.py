"""Integrate a DAK antenna azimuth with a genuine all-edge cut.
No Fourier truncation; branch-consistent primitive at the surviving arcs.
Coordinates are in the rest frame of the first antenna. Output is the
normalised average of the dimensionless eikonal combination B_j.
"""
from math import acos,atan2,cos,sin,hypot,sqrt,pi
import cmath,ctypes as ct,json,sys
import numpy as np
from v8b_build import WORK,ROOT
def logarc(c,d,p,q):
    # branch-followed difference of log(c + d exp(i phi))
    if abs(c)>abs(d):
        def log(z):return cmath.log(1+d*cmath.exp(1j*z)/c)
        return log(q)-log(p)
    if abs(c)==abs(d):
        # support endpoints or internal points on poles need limiting data
        raise ValueError('circle hits a hard ray')
    def log(z):return cmath.log(1+c*cmath.exp(-1j*z)/d)
    return 1j*(q-p)+log(q)-log(p)
def cross(a,b,r,p,q):
    if a is None or b is None:return 0.
    v=b.conjugate();den=r*r-a*v
    if den==0:
        def inv(phi):return 1/(r*cmath.exp(1j*phi)-a)
        return (inv(q)-inv(p))/(1j*v)
    return (logarc(-a,r,p,q)-logarc(r,-v,p,q))/(1j*den)
def soft_arc(h,hard,p,q):
    """Unnormalised integral on [p,q], hard=(I,K,m,n,L) as complex rays."""
    I,K,m,n,L=hard;r=sqrt(h/(1-h))
    def C(a,b):return cross(a,b,r,p,q).real
    return 2*(1+r*r)**2*(C(I,K)-C(I,L)-C(L,K)-C(m,n)+C(m,L)+C(L,n))
def bilinear(u,v):return 2*(u[3]*v[3]-u[:3]@v[:3])
def support(tri,spec,lo,hi):
    """All 10 original s_ij at phi=0. Only the three tri vectors rotate."""
    t=[*tri,*spec];arcs=[0.,2*pi]
    coeff=[]
    for i in range(5):
        for j in range(i+1,5):
            u,v=t[i],t[j]
            A,B,D=(2*(u[3]*v[3]-u[2]*v[2]),-2*(u[0]*v[0]+u[1]*v[1]),
                   2*(u[1]*v[0]-u[0]*v[1])) if i<3<=j else (bilinear(u,v),0.,0.)
            coeff.append((A,B,D));M=hypot(B,D)
            if not M:continue
            for y in (lo,hi):
                if abs(y-A)<M:
                    delta=atan2(D,B);alpha=acos((y-A)/M)
                    arcs.extend(((delta+alpha)%(2*pi),(delta-alpha)%(2*pi)))
    arcs.sort()
    for p,q in zip(arcs,arcs[1:]):
        if q<=p:continue
        v=(p+q)/2
        m=min(A+B*cos(v)+D*sin(v) for A,B,D in coeff)
        if lo<m<=hi:yield p,q
def azimuth(tri,spec,h,rays,lo=0.,hi=1.):
    arcs=list(support(tri,spec,lo,hi))
    return sum(soft_arc(h,rays,p,q) for p,q in arcs)/(2*pi),arcs
def DAK(u,v,w):
    S=u+v+w;u,v,w=u/S,v/S,w/S
    b=v/(u+v);rho=sqrt(1+4*b*(1-b)*u*v/w)
    return .5*(1+rho+v*(1+rho-2*b)/(u+w)),b,.5*(1-rho+u*(1-rho-2*b)/(v+w))
def example(t,X,ang,lam=.3):
    I=np.array([0.,0.,1.,1.])/6;K=np.array([0.,0.,-1.,1.])/6
    G=np.array([4/3,0.,0.,4/3]);L=lam*np.array([cos(ang),sin(ang),0.,1.])
    Q=I+K+G+L;norm=sqrt(bilinear(Q,Q)/2)
    I,K,G,L=[v/norm for v in (I,K,G,L)]
    k=bilinear(I,K)
    A,B,C=DAK(bilinear(I,G),bilinear(K,G),k)
    m=A*I+B*G+C*K;n=I+K+G-m
    a,b,c=DAK(X*t,X*(1-t),1-X)
    h=a*t+c*(1-t)
    si=b*t*X+c*(1-X)
    perp=sqrt(k*h*(1-h))*X*np.array([1.,0.,0.,0.])
    j=X*((1-h)*I+h*K)+perp
    i=(1-X*(1-t)-si)*I+si*K-perp*((b-c)/(a-c))
    tri=np.array([i,j,I+K-i-j])
    def ray(v):return complex(v[0],v[1])/(v[3]+v[2])
    return tri,(G,L),h,(0j,None,ray(m),ray(n),ray(L)),k
def rotate(tri,phi):
    p=tri.copy();p[:,:2]=tri[:,:2]@np.array([[cos(phi),sin(phi)],[-sin(phi),cos(phi)]])
    return p
def raw():
    """Independent original Fortran DAK and sant; no project callback changes."""
    lib=ct.CDLL(str(WORK/'k5_10.so'))
    def common(name,shape):
        return np.frombuffer((ct.c_longdouble*int(np.prod(shape))).in_dll(lib,name+'_'),
                             dtype=np.longdouble).reshape(shape)
    mom=common('pmom',(5,4));y=common('yij5',(5,5))
    lib.sant_.restype=ct.c_longdouble
    def args(*idx):return [ct.byref(ct.c_int(i)) for i in idx]
    def E(i,j):return lib.sant_(*args(i,2,j))
    def func(tri,spec,phi):
        i,j,k=rotate(tri,phi);G,L=spec
        mom[:]=np.array([i,j,G,k,L])
        y[:]=2*(np.outer(mom[:,3],mom[:,3])-mom[:,:3]@mom[:,:3].T)
        lib.pmap5to4to3_(*args(1,2,3,4,5,1,2,3))
        return (E(21,22)-E(11,13))-(E(21,23)-E(11,23))-(E(22,23)-E(13,23))
    return func
cases=[(.35,.8,1.3,.003,.013),(.042,.55,.7,.0001,.007),(.79,.9,2.7,.0008,.002),
       (.13,.35,2.1,.001,.003),(.44,1.e-5,1.1,1.e-8,1.e-7),
       (.459,2.e-5,2.9,1.e-7,1.e-6),(.35,.8,pi/2,0.,1.),(.578,4.e-6,.3,1.e-8,1.e-7)]
def check():
    from scipy.integrate import quad
    direct=raw()
    checks=[]
    for t,X,ang,lo,hi in cases:
        tri,spec,h,rays,S=example(t,X,ang)
        val,arcs=azimuth(tri,spec,h,rays,lo,hi)
        # Check masks against all ten original unrotated-coordinate edges
        hits=0
        for phi in (np.arange(4096)+.23)*(2*pi/4096):
            v=np.vstack((rotate(tri,phi),spec))
            w=(2*(np.outer(v[:,3],v[:,3])-v[:,:3]@v[:,:3].T))[np.triu_indices(5,1)]
            assert (lo<w.min()<=hi)==any(p<phi<q for p,q in arcs)
            hits+=int(lo<w.min()<=hi)
        def func(phi):return S*X**2/2*direct(tri,spec,phi)/(2*pi)
        want=sum(quad(func,p,q,epsabs=1.e-11,epsrel=1.e-11)[0] for p,q in arcs)
        print(t,X,'arcs',len(arcs),'hits',hits,'arc',val,'raw',want,'diff',want-val)
        check=dict(t=t,X=X,ang=ang,lo=lo,hi=hi,h=h,primitive=val,direct=want,arcs=arcs,hits=hits)
        checks.append(check)
        assert abs(val-want)<1.e-9*(1+abs(want))
    (ROOT/'results/v8b_az.json').write_text(json.dumps(checks,indent=1)+'\n')
if __name__=='__main__':check()
