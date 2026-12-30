"""Check the common r face through tau^6 by exact two-dimensional rotation."""
from v20rfamix_taylor import *
from v20rfamix_W import taylor
from flint import fmpq_series as Rat
from math import prod

def first():
    checks=0
    for n in (0,1):
        for k in (1,2):
            for e in (-1,0,1,2):
                for f in range(4):
                    for J,J0 in ((0,0),(0,1),(1,0)):
                        d=(0,k+1+n-f,e,f,-1)
                        if d[1]<0:continue
                        X=(0,0,e-1,2)
                        A=defaultdict(zero0)
                        for m,p in taylor(k,J,J0,1,X,d):A[m]+=p
                        for m,p in arbitrary_W(k,J,J0,1,X,d):A[m]-=p
                        assert not clean(A),(k,X,d,clean(A))
                        checks+=1
    return checks
def lagrange(n):
    # Interpolate [z^(2*n)] of z^(2*n) times the rotation polynomial.
    from flint import fmpq_poly
    z=fmpq_poly([0,1])
    vals=range(1,4*n+2)
    for j in vals:
        P=prod((z-k for k in vals if k!=j),start=fmpq_poly([1]))
        yield Q(j),P[2*n]*j**(2*n)/P(j)
def direct(n,k,e,f,J,J0,l):
    t=Rat([0,1])
    Y,S=2,3
    D,P=4,8
    g=Q(0)
    for z,w in lagrange(n):
        a=z+1/z;c=2*z+1/z
        A=Y+(1+Y)*D-2*Y*t*a+Y*t*t
        T=S*P+t*t*D
        W=S*(1+Y)*P-2*t*Y*S*c+t*t*(A+Y*S)
        R=D-2*t*a+t*t
        F=P-2*t*c+t*t
        value=(F**f)/(A*T*W**k*(1+Y+t*t)**J*(1+S+t*t)**J0*(1+Y+S+t*t)**(5+l))
        value=value*R**e if e>=0 else value/R**(-e)
        g+=w*value[2*n]/value[0]
    return g
def probe():
    z=tuple(map(Q,(4,8,14,2,3,3,4,6)))
    for n in (1,2,3):
        for params in ((1,-1,2,0,1,1),(2,2,1,1,0,2)):
            k,e,f,J7,J13,ell=params
            T=kernel_W(n,e,f,k,J7,J13,ell)
            A=sum(p[0]*prod(t**k for t,k in zip(z,key))for key,p in T.items())
            U=direct(n,*params)
            assert A==U,(n,params,A,U)
            print(n,params,len(T),A,flush=True)
def test_log():
    from v20rfamix_taylor import kernel_log
    from itertools import product
    from math import factorial
    X,P,y,h,M=map(Q,(3,4,2,5,9))
    def mon(a,k,n):return (-1)**n*rf(-a,n)*k**n/factorial(n)
    cases=0
    for swap,g,n in product(range(2),range(2),range(4)):
        a,u,v,l=-3,-2,1,-4
        base=one+X/(P*y)**swap
        eta=X*(P*y)**(1-2*swap)/M
        W=[zero0(),zero0()]
        for (j,k),c in kernel_log(n,swap,g,a,u,v,l).items():
            W[j]+=c*prod(t**i for t,i in zip((X,P,y,h,M),k))
        for i in range(2):
            for k in range(n+1):
                hyper=(rf(1+3*b,k)/rf(1+b,k)-
                       (rf(1+3*b,k-1)/rf(1+b,k-1)if k else 0))if g or k==0 else 0
                for j in range(n-k+1):
                    if (j==0)!=bool(i):continue
                    w=hyper*eta**k*(((-1)**j)*b/(j*h**j)if j else 1)
                    for p,q,r in product(range(n-k-j+1),repeat=3):
                        t=n-k-j-p-q-r
                        if t<0:continue
                        W[i]-=w*mon(one*a,1,p)*mon(u-2*b,1/h,q)*mon(one*(v-k),base,r)*mon(l+2*b,1+X/M,t)
            assert not W[i],(n,swap,g,i,W[i])
        cases+=1
    print('log',cases,flush=True)
if __name__=='__main__':
    test_log()
    print('first-order',first(),flush=True)
    probe()
