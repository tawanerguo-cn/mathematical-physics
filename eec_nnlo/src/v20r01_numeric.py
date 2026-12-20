"""Independent numerical checks in a common convergence strip.
No weight-five coefficient is estimated from these floating-point tests."""
from functools import lru_cache
from math import prod
from collections import defaultdict
import numpy as np
from scipy.special import roots_jacobi,hyp2f1
from v20r01_alpha import alpha
from v20r01_project import load,folder
from v20r01_reduce import coeff
from flint import fmpq as Q

def gauss(n,a,d):
    x,w=roots_jacobi(n,d-1,a-1)
    return (1+x)/2,w/sum(w)
def evalr(z,v):
    return float(z.u(v)/z.v(v))
def masters(p,f,b,n):
    A=hyp2f1(1,b,1+2*b,p)/2
    U=hyp2f1(1,b,1+b,1-1/f)
    V=hyp2f1(1,b,1+b,1-1/(1-f))
    K,W=gauss(n,b,b)
    d,D=gauss(n,2*b,1)
    X=1-p*f
    J=0
    for i,w in zip(K,W):
        for j,y in zip(d,D):
            J+=w*y/(1-p*(i*j+(1-j)*f))
    return 1,A,U,V,X*J/2
def alphas(n=100):
    # Test mixed moments on L+R=1 and L+R<1 before the t integration.
    p=0.58;f=0.42;v=Q(29,4);b=float(v)
    Y=masters(p,f,b,n)
    t,w=gauss(n,b,b)
    err=0.
    cases=[(2,2,3,4,2,0),(2,1,0,0,3,2),(3,2,1,0,2,3),
           (3,3,1,2,2,0),(3,0,1,0,3,2),(3,0,0,0,0,3),
           (3,3,0,2,0,0),(3,0,3,0,2,0),(3,1,4,2,1,2)]
    for ni,l,r,u,h,k in cases:
        d,D=(gauss(n,2*b,1) if ni==3 else (np.array([1.]),np.array([1.])))
        L=d[:,None]*(1-t)
        R=d[:,None]*t
        U=R+(1-d[:,None])*f
        Z=L**l*R**r/(U**u*(1-U)**h*(1-p*U)**k)
        direct=(D@Z@w)/(2*b if ni==3 else 1)
        closed=sum(evalr(a,v)*Y[i]*prod(j**k for j,k in zip((p,1-p,f,1-f,1-p*f,1-p+p*f),powers))
                   for (i,*powers),a in alpha(ni,l,r,u,h,k).items())
        err=max(err,abs(direct-closed)/(1+abs(direct)))
    return dict(points=n,shapes=len(cases),max_scaled_error=float(err))
def energy(n=40,v=Q(19,8),order=0):
    # Integrate the actual five projected functions (alpha.gz) vs their
    # integrated logarithmic forms after both rational IBP reductions.
    b=float(v)
    u,du=gauss(n,1+6*b,b-1-order)
    t,dt=gauss(n,3*b,3*b)
    p,f=np.meshgrid(u,t,indexing='ij')
    wt=du[:,None]*dt[None,:]*(1-p)**(2+order)*f*(1-f)
    Y=masters(p,f,b,n)
    poles=1/p,1/(p-1),1/(p-2)
    x=1/f,1/(f-1),1/(f-1/p),1/(f-1+1/p)
    J={(j,5*l+i):np.sum(wt*p0*x0*y)for j,p0 in enumerate(poles)
       for l,x0 in enumerate(x)for i,y in enumerate(Y)}
    D=defaultdict(float)
    ref=defaultdict(float)
    if order:
        from v20r01_poles import source
        iterator=source(order)
    else:iterator=coeff(0)
    for (c,k,j,i),q in iterator:
        D[c,k]+=evalr(q,v)*J[j,i]
    base=folder(f'next{order}')if order else folder(0)
    for (c,k,i),(e,d,A)in load(base/'alpha.gz'):
        a=A.subs({'b':v})
        w=d(v)
        z=np.zeros(tuple(1+int(j)for j in a.degrees()[:2]))
        for (i1,i2,_),t0 in a.terms():z[int(i1),int(i2)]=float(t0/w)
        value=np.polynomial.polynomial.polyval2d(p,f,z)
        ref[c,k]+=np.sum(wt*Y[i]*value*prod(j**r for j,r in zip((p,1-p,f,1-f,1-p*f,1-p+p*f),e)))
    assert set(ref)==set(D)
    err={k:abs(ref[k]-D[k])/(1+abs(ref[k]))for k in ref}
    return dict(n=n,b=str(v),components=len(err),max_scaled_error=float(max(err.values())),
                worst=list(max(err,key=err.get)),max_absolute_value=float(max(abs(w)for w in ref.values())))
if __name__=='__main__':
    print(alphas())
    print(energy(28))
    print(energy(48))

def exterior(g,radius=.1,nodes=28):
    """At an interior point compare the raw outer formula on a sqrt(z) circle
    against pwden before the t integral. No Taylor or spin recurrence is used
    on the contour side. The phi rule integrates polynomials up to degree 15."""
    from scipy.special import gamma,binom,roots_jacobi
    from math import factorial as fac,comb
    from v20r01_front import selected,pwden,load_source
    _,_,E,N,I,_=next(x for x in selected()if x[0]==g)
    O=[a for a in range(len(N))if a not in I]
    X,Y,T,L,R,B=Q(29,100),Q(37,100),Q(9,20),Q(2,7),Q(3,7),Q(11,8)
    if len(I)==2:R=1-L
    x,y,t,l,r,b=map(float,[X,Y,T,L,R,B]);m=1-x-y
    M=1-l-r
    u,w=roots_jacobi(8,b-.5,b-.5);w=w/sum(w)
    rho=radius*np.exp(2j*np.pi*np.arange(nodes)[:,None]/nodes)
    z=rho**2
    G=x*y*z
    Z0=(m+G)/((1-x*z)*(1-y*z))
    V=t+(1-2*t)*z*Z0+2*rho*np.sqrt(Z0*(1-z*Z0)*t*(1-t))*u
    edge={3:G,5:(x-G)*t,6:(y-G)*V,9:(x-G)*(1-t),10:(y-G)*(1-V),12:m+G}
    def inv(j):return sum(v for k,v in edge.items()if j&k==k)
    outer=[sum(d*inv(N[i]^N[a])for i,d in zip(I,([l,M,r]if len(I)==3 else [l,r])))for a in O]
    cross=inv(N[O[0]]^N[O[1]])if len(O)==2 else 0
    denom=prod(inv(a)for a in E if a!=3)
    data=defaultdict(complex)
    for (c,q,h,p,*uv),tab in load_source(g,0):
        raw=defaultdict(float)
        for (*j,i0,i1,i2,jb),v in tab.items():raw[tuple(j)]+=float(v)*l**i0*r**i1*M**i2*b**jb
        e0=sum(v*prod(edge[a]**k for a,k in zip((5,9,6,10,12),j)if k)for j,v in raw.items())
        for a in range(1-q if O else 1):
            for j in range(1+a if len(O)==2 else 1):
                F=G**(q+a)*(l*r)**a*gamma(-h-a-b)*binom(p-2*b,a-j)*(-cross)**j/fac(j)
                s=a-j
                for d in range(s+1 if len(O)==2 else 1):
                    W=prod(fac(k+v)/Q0**(k+v+1)for k,v,Q0 in zip(uv,(s-d+j,d+j),outer))
                    data[c]+=F*comb(s,d)*W*e0/denom
    raw={}
    for c,F in data.items():
        val=(((1-z)*(1+G/m))**b*F)@w
        for k in (-3,-2,-1,0):raw[c,k]=(val/z[:,0]**k).mean()
    sw,out=pwden(E,N,I,g,0)
    xx,yy=(Y,X)if sw else (X,Y)
    P=xx+yy;A=R+xx/P*(1-L-R)
    vv=(X,Y,1-P,T,1-T,P,1-X,1-Y,A,1-A,1-P*A)
    aa=E.count(3)
    mult=gamma(-aa-b)/prod(1+j+b for j in range(aa+1))
    ans=defaultdict(Q)
    for (c,k,key),F in out.items():ans[c,k]+=F(X,Y,T,R,L,B,0,0)/prod(w**p for p,w in zip(key,vv))
    err=max(abs(raw[c,k]-mult*float(ans[c,k]))/(1+abs(raw[c,k]))for c,k in raw)
    return dict(group=g,nodes=nodes,radius=radius,max_scaled_error=float(err),colors=len(data))

