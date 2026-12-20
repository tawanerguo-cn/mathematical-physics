"""Exact Beta/3F2 multiple series defining the scalar left by the parallel Gram cut.
Use v20jetdbl_quad to evaluate the full argument efficiently.
"""
from functools import lru_cache
from math import comb,factorial,prod
import mpmath as mp

def partitions(total,n):
    if n==1:
        yield (total,)
        return
    for a in range(total+1):
        for v in partitions(total-a,n-1):yield (a,*v)

def simplexbeta(u,v,A,B,be,hyp):
    # int_{X+Y<1} X^u Y^v (1-X)^A (1-Y)^B dX dY
    return be(u+1,A+v+2)*hyp((-B,v+1,A+v+2),(v+2,A+v+u+3),1)/(v+1)

def angular(I,j,d,e,b,be):
    # b^2 times the Dirichlet moment of H^I G^j t^d (1-t)^e.
    return sum(b**2*comb(d,k)*comb(e,r)*be(b+k,b+r)*be(1+d-k,1+e-r)*
               be(2*b+I+k+r,2+j+d+e-k-r)for k in range(d+1)for r in range(e+1))

def pref(b):
    return 8*mp.exp(-3*mp.euler*b)*mp.gamma(3-2*b)*mp.beta(2+4*b,3+2*b)/((1+b)*mp.gamma(1+b))

class Series:
    """For formal expressions pass a SymPy variable b and symbolic=True.
    Summation labels (n,k,l,i,j,a,f,d,e) are non-negative, k<=n."""
    def __init__(self,b,symbolic=False):
        self.b=b
        if symbolic:
            import sympy as s
            self.be=lru_cache(None)(s.beta);self.rf=lru_cache(None)(s.rf)
            self.D=lru_cache(None)(lambda u,v,A,B:simplexbeta(u,v,A,B,self.be,s.hyper))
        else:
            self.be=lru_cache(None)(mp.beta);self.rf=lru_cache(None)(mp.rf)
            self.D=lru_cache(None)(lambda u,v,A,B:simplexbeta(u,v,A,B,self.be,mp.hyper))
        self.M=lru_cache(None)(lambda I,j,d,e:angular(I,j,d,e,b,self.be))
    def term(self,n,k,l,i,j,a,f,d,e):
        b=self.b;rf=self.rf
        t=rf(3-2*b,n)*rf(2+4*b,n)*comb(n,k)/(rf(5+6*b,n)*factorial(n))
        t*=rf(b-1,l)*rf(1+b+k,i+j)*rf(4+8*b,a+f+d+e)/prod(map(factorial,(l,i,j,a,f,d,e)))
        t*=self.be(2+2*b+k+l+i+j+d+e,5+6*b+n+a+f)
        t*=self.D(a+e+l+j,f+d+l+j,3+6*b+f-l-j,3+6*b-l-j)
        return t*self.M(k+i,j,d,e)
    def block(self,N):
        return sum(self.term(n,k,*t)for n,*t in partitions(N,8)for k in range(n+1))
def reference(n,b,d):
    """A damped direct 6-dimensional check using independent Jacobi quadrature."""
    import numpy as np
    from scipy.special import roots_jacobi,beta,hyp2f1
    def grid(index,x=1,y=1):
        z,w=roots_jacobi(n,y-1,x-1)
        shape=[1]*6;shape[index]=n
        return ((1+z)/2).reshape(shape),(w*beta(x,y)/w.sum()).reshape(shape)
    X,W=grid(0,1,5+6*b);u,U=grid(1);Y=u*(1-X)
    c,C=grid(2,2+2*b,5+6*b)
    H,V=grid(3,2*b,2)
    p,P=grid(4,b,b)
    q,Q=grid(5)
    t=H*p+(1-H)*q
    eta=X*Y/((1-X)*(1-Y))
    den=1-d*c*(H+eta*(1-H))
    space=1-d*((1-c)*(X+(1-X)*Y)+c*(X*(1-t)+Y*t))
    z=d*(1-c)*(1+c*H/den)
    s=V*(1-d*c*eta)**(1-b)*den**(-1-b)*hyp2f1(3-2*b,2+4*b,5+6*b,z)
    return float(pref(b))*b*b*np.sum(W*U*C*P*Q*(1-Y)**(3+6*b)*s/space**(4+8*b))

if __name__=='__main__':
    mp.mp.dps=25
    b=mp.mpf('0.125')
    T=Series(b);c=[]
    for i in range(6):
        c.append(T.block(i));print(i,mp.nstr(c[-1],12),flush=True)
    for d in [.01,.005]:
        v=mp.fsum(x*d**i for i,x in enumerate(c))*pref(b)
        print(d,v,reference(10,float(b),d),reference(13,float(b),d),flush=True)
