"""Independent subtraction in the ordered sector (1-x)>(1-y), through u^0."""
import numpy as np
from scipy.special import zeta, roots_legendre
from math import log, pi
from v14wall import root,cols,analytic,Z2,json
def grid(n):
    # Two symmetric halves. Work near both ends in local coordinates.
    a,h=roots_legendre(n)
    a=(1+a)/2
    v=a**5/2
    w=h*1.25*a**4
    return np.r_[v,1-v],np.r_[1-v,v],np.tile(w,2)
def exp_series(u,n):
    v=[1]
    for k in range(1,n):v.append(v[-1]*u/k)
    return v
def normal():
    v=-7*Z2/2
    return np.array([1.,0.,v,5*zeta(3.),v*v/2-31*zeta(4.)/4])
def compute(z,n):
    # r=1-x, s=1-y, w=s/r. Radial plus signs at r=0 and w=0.
    r,x,dr=grid(n)
    w=r;cr=x
    R=r[:,None];W=w[None,:];X=x[:,None]
    A=R*X
    Y=X+R*cr[None,:]
    B=R*W*Y
    ln0=2*np.log(r)
    ln2=ln0[:,None]+ln0[None,:]
    weights=dr/r
    weight2=weights[:,None]*weights[None,:]
    j=2*n
    # Polynomial times e^(u L), collect the terms by signed quadrature.
    def ap(a,b):
        qa=2-3*a;qb=2-3*b;ga=2*(1-a)**2;gb=2*(1-b)**2
        def ff(X):return 2*X-4*X**2
        def col(qa,a,b,gb):
            return [[qa*gb,a*gb],[qa*ff(b),a*ff(b)+qa*(4*b*b)] +
                    [(-1)**m*4*b*b*(a-qa) for m in range(2,5)]]
        return [[qa*qb,a*qb+b*qa,a*b],*col(qb,b,a,ga),*col(qa,a,b,gb)]
    # (r,w), (r,0), (0,w) and origin
    def polys(a,b,L):
        u=[]
        for row in ap(a,b):
            u.append(np.stack([np.broadcast_to(t,(L,)) for t in row+[0]*(5-len(row))]))
        return np.stack(u)
    m=j*j
    p00=polys(0.,0.,1)
    p10=polys(A.ravel(),0.,j)
    p11=polys(np.broadcast_to(A,B.shape).ravel(),B.ravel(),m)
    # (2u)^2 times the regulated sector.
    # ln(F(0,w)/w) differs from ln(F(r,0)/(rw)), handled separately.
    lin=np.concatenate([p10,p00*np.ones(j),-2*p00*np.ones(j)],axis=-1)*np.tile(2*weights,3)
    # Combine all four signed terms in the bulk.
    bulk=np.concatenate([p11[:,:3],-np.repeat(p10[:,:3],j,axis=-1),
                         -np.tile(p00[:,:3],(1,1,m)),np.tile(p00[:,:3],(1,1,m))],axis=-1)
    bulk*=np.tile(4*weight2.ravel(),4)
    def add(c,p,L,offset):
        h=len(c[0])-offset
        for k,b in enumerate(exp_series(L,h)):
            c[:,offset+k:]+=np.sum(p[:,:h-k]*b,axis=-1)
    out=np.zeros((6,5))
    for t,tt,dt in zip(*grid(n)):
        l=tt+(1-z)*t
        H=z*t*tt/l;J=(1-z)*t/l;K=tt
        log0=2*log(K)
        # F/(r w)=(J+Hrw)(K+Hr)/(J+wK+Hrw)
        l10=2*np.log(x*(K+H*r))
        l01=2*np.log(J*K/(J+w*K))
        l11=2*np.log(X*Y*(J+H*R*W)*(K+H*R)/(J+W*K+H*R*W))
        res=np.zeros((5,5))
        add(res,p00,log0,0)
        add(res,lin,np.concatenate([ln0+l10,ln0+l01,ln0+log0]),1)
        add(res,bulk,np.concatenate([(ln2+l11).ravel(),(ln2+l10[:,None]).ravel(),
             (ln2+l01[None,:]).ravel(),(ln2+log0).ravel()]),2)
        for a,i,(D,V,U) in [(0,0,(H,J,K)),(1,1,(K,H,J)),(3,2,(K,H,J)),(1,3,(J,H,K)),(3,4,(J,H,K))]:
            f=np.convolve([2*D+V*V+U*U,(U+V)**2],res[i])[:5]
            f=np.convolve(f,exp_series(log(H*J*K),5))[:5]
            out[a]+=f*(dt*(t*tt)**2/(4*l**3*U*V))
    return np.array([np.convolve(v,normal())[:5] for v in out])
def scaled(a,b):return float(np.max(np.abs(a-b)/(1+np.abs(b))))
if __name__=='__main__':
    import time
    for z in (.01,.5,.99):
        a=analytic(z);p=None
        for n in (8,12,18,24,32):
            t=time.time()
            v=compute(z,n)
            print(z,n,scaled(v[:,:3],a),scaled(v,p) if p is not None else None,time.time()-t,flush=True)
            p=v
        print(a,v)

def contour(z,n=15,m=20,radius=.065):
    """Cross-check by sampling complex u in the full integrand, no AP expansion."""
    from scipy.special import gamma
    t,c,h=[np.longdouble(v) for v in grid(n)]
    r=np.r_[t,0.][None,:,None]
    w=np.r_[t,0.][None,None,:]
    x=np.r_[c,1.][None,:,None]
    y=x+r*np.r_[c,1.][None,None,:]
    X=r*x;Y=r*w*y
    T=t[:,None,None];C=c[:,None,None]
    L=1-z*T
    H=z*T*C/L;J=T*(1-z)/L;K=C
    U=(H*J*K)*((x*y)*(J+H*r*w)*(K+H*r)/(J+w*K+H*r*w))**2
    row=np.zeros((6,5))
    for k in range(m//2+1):
        u=radius*np.exp(2j*pi*k/m)
        weights=2*u*h*t**(2*u-1)
        a=np.r_[weights,1-weights.sum()]
        G=gamma(1+u)*np.exp(-3*np.euler_gamma*u)/gamma(1+2*u)**2
        W=h[:,None,None]*a[None,:,None]*a[None,None,:]*(T*C)**2*G*U**u/(4*L**3)
        def N(a,b,c):return (2*a+(1+u)*(b*b+c*c)+2*u*b*c)/(b*c)
        def Q(X):return 2-(3-u)*X
        def mix(f):return N(K,H,J)*f(X)*Q(Y)+N(J,K,H)*f(Y)*Q(X)
        def mean(F):return np.sum(W*F)
        values=np.array([mean(N(H,J,K)*Q(X)*Q(Y)),mean(mix(lambda X:2*(1-X)**2)),0,
            mean(mix(lambda X:2*X*(1-2*X/(1+u)))),0,0])
        row+=np.real(values[:,None]/u**np.arange(5))*(1 if k in (0,m//2) else 2)/m
    return row
