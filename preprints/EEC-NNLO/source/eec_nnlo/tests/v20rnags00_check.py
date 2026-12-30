"""Independent Dirichlet moments of the flat direction, and incomplete beta checks."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(930)
from v20rnags00_beta import *
from v20rnags00_faces import instructions
from math import factorial,prod,comb
import mpmath as mp
from itertools import product

@lru_cache(None)
def moment(p,q,r,k,f):
    # Dirichlet moment of B^k, B=alpha_3 + f alpha_2.
    return sum(Q(comb(k,j)*factorial(p)*factorial(q+j)*factorial(r+k-j),
                factorial(2+p+q+r+k))*f**j for j in range(k+1))
@lru_cache(None)
def lower(j,p,q,r,k,f):
    assert (p,q,r)[j-1]==0
    # Same moment restricted to alpha_j=0.
    return sum(Q(comb(k,h)*factorial(p)*factorial(q+h)*factorial(r+k-h),
                   factorial(1+p+q+r+k))*f**h
                for h in range(k+1)if (p,q+h,r+k-h)[j-1]==0)
def check_moment(total=10):
    count=0
    for f in (Q(2,5),Q(5,13)):
        x,y,P=f,1-f,Q(1)
        for m,n,d in product(range(total+1),repeat=3):
            if m+n+d>total:continue
            for p in (1,2,3):
                sc=[]
                for j in (1,2,3):
                    if p==j:continue
                    for w,v,q in instructions((0,m,n,d,0),p,j):
                        sc.append((j,v,q*x**w[0]*y**w[1]*P**w[5]))
                for k in range(5):
                    a=moment(m,n,d,k,f)
                    b=sum(u*lower(j,*nu[1:4],k,f)for j,nu,u in sc)
                    assert a==b,(p,k,m,n,d,a,b)
                    count+=1
    return count

def real(q,b):
    def pol(t):return mp.polyval([mp.mpf(str(v))for v in reversed(t.coeffs())],b)
    return pol(q.u)/pol(q.v)
def check_beta():
    mp.mp.dps=65
    l=mp.mpf(7)/20;B=mp.mpf(37)/100
    Y=2*B*mp.betainc(2*B,2*B,l,1)
    Phi=(l*(1-l))**(2*B)
    errs=[]
    for a,d in product(range(-14,16),range(0,15)):
        q=sum(real(v,B)*l**i*(1-l)**j*(Y if c else Phi)for(c,i,j),v in ints(a,d).items())
        z=B*mp.betainc(a+2*B,d+2*B,l,1)
        errs.append(abs(z-q)/(1+abs(z)))
    assert max(errs)<mp.mpf('1e-46')
    return len(errs),str(max(errs))
def check_double():
    import numpy as np
    from scipy.special import roots_jacobi,roots_legendre
    mp.mp.dps=55
    l=mp.mpf(7)/20;B=mp.mpf(37)/100
    Y=2*B*mp.betainc(2*B,2*B,l,1)
    Phi=(l*(1-l))**(2*B)
    u,t=roots_legendre(10);u=(1+u)/2;t=t/2
    L=float(l);b=float(B)
    err=[]
    for rx,ry in [(2,2),(0,4),(4,0),(-1,0)]:
        w,s=roots_jacobi(36,ry+2*b,0)
        f=L+(1-L)*(1+w)/2
        s=s/sum(s)*(1-L)**(ry+2*b+1)/(ry+2*b+1)
        U=(L/f)[:,None]*u
        P=1-L-(1-f[:,None])*U
        R=L-f[:,None]*U
        for m,n,d in product(range(7),repeat=3):
            if m+n+d>6:continue
            exact=projected_rational(rx,ry,m,n,d,100)
            y=sum(real(v,B)*l**i*(1-l)**j*(Y if c else Phi)for(c,i,j),v in exact.items())
            z=b*sum(s*f**(rx+2*b)*L/f*((P**m*U**n*R**d)@t))
            err.append(float(abs(y-z)/abs(y)))
    assert max(err)<2e-11
    return len(err),max(err)

def simple_reference(a):
    # The original seven axes with no marginalization.
    N,E=list(groups())[70]
    sub={(0,(0,)*10,(0,)*5,a):Poly([1])}
    p=best(N,E)
    K=Pack(N,E,p[2],8)
    A=K.packed(sub,0)[0,0]
    x,_=push(K.D,A,p[-1],'check7','strong',False)
    D=parent(N,sub,0)
    p=best(triangle,())
    B,C=packbeta(D,p[2],0)
    y,_=push(B,C,p[-1],'check5','strong',False,extra=1)
    for h in set(x)|set(y):
        assert not s.expand(s.sympify(x.get(h,0))-s.sympify(y.get(h,0))),(h,x,y)
    return x
if __name__=='__main__':
    t=check_moment()
    u=check_beta()
    z=check_double()
    print(t,u,z,flush=True)
    r=simple_reference(3)
    atomic(results/'v20rnags00_check.json',dict(moment=t,beta=u,double=z,seven_axes_reference=r))

