"""IBP for five-body two-axis RR integrals. Variables are those of v7ward.md."""
from functools import lru_cache
from math import comb, factorial
from pathlib import Path
import json
import numpy as np
from scipy.special import beta, gamma, hyp2f1, poch
from scipy.integrate import quad
import v4r_sector as old

ROOT = Path(__file__).resolve().parents[1]

def connection(x, r, lam, c=None, exact=False):
    """Return matrices dF/dx_i for basis (1,H_1,...,H_m), one or two blocks.
    r[0] is always the exponent at s=1, excluding lam."""
    if exact:
        import sympy as sp
        eye = list(sp.eye(len(r)*(1+int(c is not None))).row(i)
                   for i in range(len(r)*(1+int(c is not None))))
    else:
        eye = np.eye(len(r)*(1+int(c is not None)))
    d=len(r)
    assert d==len(x)+1
    y=[1]+list(x)
    mat=[[] for _ in x]
    for src in range(1+int(c is not None)):
        basis = eye[d*src:d*(src+1)]
        ex = [r[0]+(0 if src else lam)]+list(r[1:])
        den = sum(ex)+(c if src else 1)
        one = basis[0]
        single = [(den*one-sum((ex[i]*basis[i] for i in range(1,d)),0*one)-
                   src*eye[0])/ex[0]]+list(basis[1:])
        def pair(i,j):
            if i!=j:return (y[i]*single[i]-y[j]*single[j])/(y[i]-y[j])
            return ((1-den)*single[i]+sum((ex[l]*pair(i,l) for l in range(d) if l!=i),0*one)
                    +src*eye[i])/(1-ex[i])
        for i in range(1,d):
            mat[i-1].append(-ex[i]*(single[i]-one)/y[i])
            for j in range(1,d):
                mat[i-1].append((int(i==j)-ex[i])*(pair(i,j)-single[j])/y[i])
    if exact:return [sp.Matrix.vstack(*a) for a in mat]
    return np.array(mat)

@lru_cache(None)
def boundary(r,lam,c,N):
    """M(0)..M(N-1), double precision in a convergent dimension."""
    if lam+r+2<=0 or (c is not None and c<=0):raise ValueError('use analytic continuation')
    source=beta(1+np.arange(N),lam+r+(1 if c is None else 2))
    if c is None:return source
    m=np.empty(N)
    # Euler transform, regular integrand for c>0, lam+r+2>0.
    m[0]=quad(lambda y:hyp2f1(lam+2-c,1,lam+2,y)*y**(lam+r+1),
              0,1,epsabs=1e-14,epsrel=1e-13)[0]/(lam+1)
    for n in range(N-1):m[n+1]=((n+c)*m[n]-source[n])/(n+c+1+r)
    return m

def series(x,r,lam,c=None,N=220):
    # Geometric expansion is *only* of the already reduced basis in x_i.
    # Use matrices for continuation when x_i approach a singular divisor.
    def col(idx):
        cf=[1.]
        for i,t in enumerate(x,1):
            a=1.*(idx==i)-r[i]
            cf=np.convolve(cf,np.r_[1.,np.cumprod(t*(a+np.arange(N-1))/np.arange(1,N))])[:N]
        return cf
    return np.array([boundary(r[0],lam,t,N) @ np.array([col(j) for j in range(len(r))]).T
                     for t in ([None,c] if c is not None else [None])]).ravel()

def kernel(h,alpha,Z,N=220):
    """Angular and radial factors for one massless plus one massive spoke."""
    X=1-alpha
    Y=X+alpha*Z
    C=(2*h-1)/(h-1)
    @lru_cache(None)
    def J(spoke,j,g):
        # a=2h-spoke, exponent is t^(a-1+j); W uses a+b-2-k.
        if j>0:return sum((-1)**l*comb(j,l)*J(spoke,0,g+l) for l in range(j+1))
        k=-j
        a=2*h-spoke;b=h+g
        r=spoke-h;lam=a+b-2-k
        args=([X,Y],[r,r,-1]) if spoke else ([X],[r,r])
        pref=gamma(a)*gamma(b)/(gamma(lam+1)*beta(2*h,h))*(C if spoke else 1)
        if not k:return pref*series(*args,lam,None,N)[0]
        return pref*sum((-1)**(k-l)*series(*args,lam,a-l,N)[len(args[1])]/
                        (factorial(k-l)*factorial(l-1)) for l in range(1,k+1))
    @lru_cache(None)
    def raw(spoke,q):
        return ((C*poch(h,q)/poch(2*h-1,q)*hyp2f1(-q,1,h,1-Z)) if spoke
                else poch(h,q)/poch(2*h,q))
    @lru_cache(None)
    def V(spoke,j,q,g):
        if q==0:return J(spoke,j,g)
        f=(C if spoke else 1)*beta(2*h-spoke+j-1,h+g)/beta(2*h,h)*raw(spoke,q-1)/(C if spoke else 1)
        return (V(spoke,j-1,q-1,g)-X*V(spoke,j,q-1,g)-f)/alpha
    @lru_cache(None)
    def moment(t,p,q,g):
        # requested t^(t-1) u^(p-1) v^q (1-t)^g / (1-t*L)
        if p==0:return V(1,t,q,g)
        ans=0.
        for l in range((p-1)//2+1):
            d=p-1-2*l
            coef=comb(p-1,2*l)*(4*Z*(1-Z))**l*poch(.5,l)/poch(h,l)
            for i in range(l+1):
                for j in range(d+1):
                    ans+=coef*comb(l,i)*(-1)**i*comb(d,j)*Z**(d-j)*(1-2*Z)**j*V(0,t-1,q+l+i+j,g)
        return ans
    return moment

@lru_cache(None)
def rows(i,j):
    tab,d=old.direction(i,j)
    return old.serial(tab),d

def twenty(x,y,z,h,N=220):
    R=z*x*y;m=1-x-y+R;A=x-R;B=y-R;U=1-y;V=1-x
    Z=m*R/(A*B)
    mats={1:kernel(h,B/V,Z,N),4:kernel(h,A/U,Z,N)}
    out={}
    for i,j in old.residual()[6:]:
        tab,d=rows(i,j)
        assert set(d).issuperset({14,17} if i==1 else {13,18})
        pref=1/(U**d.count(29)*V**d.count(30)*(A*V if i==1 else B*U))
        val=0
        for (a,b,c,M,t,p,q,g),num,den in tab:
            coeff=np.polyval(num[::-1],1-h)/np.polyval(den[::-1],1-h)
            val+=coeff*A**a*B**b*R**c*m**M*mats[i](t,p if i==1 else q,q if i==1 else p,g)
        out[f'{i}_{j}']=val*pref
    return out

def original(x,y,z,h,n,order):
    from v4r_check import direct,jac
    # direct(...,fixed_t=...) uses complementary u and v channels.
    # Integrate t after summing those channels, absorb known endpoint factors.
    out={}
    for t,w in zip(*jac(n,2*h-3,h-2)):
        for e,f in [(x,y),(y,x)]:
            data=direct(e,f,z,2*h+2,both=True,order=order,fixed_t=t)
            for k,v in data.items():
                out[k]=out.get(k,0.)+v*w*t**3*(1-t)**2/beta(2*h,h)
    return out

if __name__=='__main__':
    import sys
    x,y,z,h=.38,.29,.725,6.25
    a=twenty(x,y,z,h)
    if '--full' in sys.argv:
        refs=[original(x,y,z,h,n,o) for n,o in [(10,10),(18,16)]]
        w=dict(params=[x,y,z,h],old_trace=refs,angular_IBP=a,
               scaled_differences=[{k:abs(v-b[k])/(1+abs(b[k])) for k,v in a.items()} for b in refs])
        print([max(row.values()) for row in w['scaled_differences']])
        (ROOT/'results/v7ward.json').write_text(json.dumps(w,indent=2)+'\n')
    else:print(a)
