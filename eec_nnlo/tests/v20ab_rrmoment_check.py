"""Direct mass subtraction on the nontrivial PP chart (011, last cone)."""
from v20ab_build import ROOT,bind
from v20ab_pp import borntrace
from scipy.special import roots_legendre
from v20ab_sphere import traces
import numpy as np,json,time
from math import prod
def check_powers():
    low=[]
    for d,l in traces().items():
        exps=[3-sum(int(i in (2,3,4)) for i in d)+sum(int(m not in (2,4)) for m in ms)
              -int(2 in d and 5 in d) for ms,j,c in l if not j]
        if exps:low.append(min(exps))
    assert min(low)>=0

def ll(x,y,z,m,r):
    W=z*x*y
    A=x-W;B=y-W;u=m*(1-r)
    L={3:u+A,4:1-y,6:u+B,7:1-x}
    dot=[W/2,0,0,A/2,B/2,r*m/2,u]
    c=0
    for d,row in traces().items():
        if not (2 in d and 5 in d):continue
        n=sum(h*prod(dot[j] for j in ms) for ms,i,h in row if not i)
        c+=n/prod(L[j] for j in d if j in L)
    return 2*c/(m*W)

def moments(x,w):
    # ∫ x^a P_j(2x-1) = (a-j+1)_j / (a+1)_{j+1}.
    # Differentiate at a=0 twice.
    n=len(x)
    from numpy.polynomial.legendre import legvander
    v=legvander(2*x-1,n-1)
    m=[-1]+[(-1)**(j+1)*(2*j+1)/(j*(j+1)) for j in range(1,n)]
    h=np.r_[0,np.cumsum(1/np.arange(1,n+1))]
    t=[2]+[-2*m[j]*(h[j-1]+h[j+1]) for j in range(1,n)]
    return (v@m)-np.log(x),(v@t)-np.log(x)**2

def direct(z,n,weighted=False):
    a,w=roots_legendre(n);a=(1+a)*.5;w=w*.5
    y=a*a*(3-2*a)
    wy=w*6*a*(1-a)
    if weighted:y,wy=a,w
    X,Y,R=[v.ravel() for v in np.meshgrid(y,y,a,indexing='ij')]
    W=np.einsum('i,j,k->ijk',wy,wy,w).ravel()
    q=1/(1+(1-z)**.5)
    T=1-X*Y/2
    U=q*X
    D=1-z*U
    V=(1-U)/D
    g=z*U*V
    x=U*T;yy=V*T
    H=1-R/2
    m=X*Y/2*(1-g*T)
    Z=z*m/(1-z+z*m)
    # Use invariants consistent with the binary point passed to the raw C++ code.
    x0=x.astype(np.longdouble);y0=yy.astype(np.longdouble)
    m0=1-x0-y0+z*x0*y0
    B=borntrace(1-x0,1-y0,m0,z*x0*y0)
    C=bind(True,True)(np.stack([x,yy,0*x+z,R/2],axis=1))[:,0]
    F=q*X/4*T*(1-g)/D*(x*yy)**2/(24*R/2)*(C/H-8*B*np.log(z*m0/(1-z+z*m0))/m0)
    # The only eta^{-1} term is the coalescing light-light primitive.
    G=borntrace(1-U,1-V,0,g)
    L=q*(U*V)**2*G/(6*D*H)
    c=np.log(z*X*(1-g)/(2*(1-z)))
    b=np.log(X*(1-g)*H/2)
    residual=F-L*(np.log(Y)+c)/Y
    if weighted:
        # Extract the log coefficient directly from the four double-light terms.
        Cll=ll(x0,y0,z,m0,R/2)
        Q=q*X/4*T*(1-g)/D*(x*yy)**2/(24*R/2)*(Cll/H-8*B/m0)
        dx,dx2=moments(a,w)
        di,dj=[v.ravel() for v in np.meshgrid(dx,dx,a,indexing='ij')[:2]]
        d2=np.broadcast_to(dx2[:,None,None],(n,n,n)).ravel()
        residual+=(Q-L/Y)*(di+dj)+L*((c-np.log(X))*di+d2/2)
    vals=[-L,L*(c-b),residual+L*(c*b-b*b/2)]
    return [float(W@v) for v in vals]
if __name__=='__main__':
    check_powers()
    out=[]
    for n,weighted in [(14,False),(22,False),(18,True)]:
        st=time.time()
        r=direct(.5,n,weighted)
        print(n,r,time.time()-st,flush=True)
        out.append(dict(z=.5,n=n,weighted=weighted,raw_coeffs=r))
    (ROOT/'results/v20ab_rrmoment_check.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
