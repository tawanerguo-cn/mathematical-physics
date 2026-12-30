"""Independent quadrature of the 5 original variables without harmonic reduction."""
from v18answer import *
import numpy as np
from scipy.special import roots_jacobi,beta,gamma
from functools import lru_cache
def run(h=6.37,orders=(24,48,96)):
    mp.dps=42;ctx.prec=340
    shapes=sorted(set(p for c,k,p in assemble())|{(0,)*8})
    exact=integrals(C(str(h)),shapes,214)
    res=[]
    for n in orders:
        @lru_cache(None)
        def jac(a,b):
            x,w=roots_jacobi(n,b-1,a-1)
            return (x+1)/2,w/w.sum()*beta(a,b)
        @lru_cache(None)
        def orient(a,b,c,d,F):
            if min(c,d)<min(a,b):a,b,c,d=c,d,a,b
            T,w=jac(h+F,h);A,u=jac(h+a,h+b);p,v=jac(h-.5,h-.5)
            t=T[:,None,None];A=A[None,:,None]
            B=A+t-2*A*t-2*np.sqrt(A*(1-A)*t*(1-t))*(2*p-1)
            wt=w*((B**c*(1-B)**d@v)@u)/beta(h,h)**2/beta(h-.5,h-.5)
            return T,wt
        Z=gamma(2*h)**3*gamma(h)/gamma(4*h)/gamma(3*h)
        def compute(a,b,c,d,E,F,g,k):
            q=4*h+a+b+c+d+E+F+g+k
            U,V=2*h+a+b+E,2*h+c+d+E
            x,u=jac(U,q-g-U);y,v=jac(V,q-k-V)
            t,w=orient(a,b,c,d,F)
            # Two fractional-linear substitutions. Remaining denominator powers k and g+V-q.
            w=w*t**((E-F)/2)
            def inner(t):
                t=t[:,None];s=np.sqrt(t);B=1-x+s*x
                R=(s+(1-s)*x)**(g+V-q)*B**(-k-V)*u
                if not k:return R.sum(1)*v.sum()
                W=(s[:,:,None]*B[:,:,None]+(1-t)[:,:,None]*x[None,:,None]*y)**k
                return np.sum(R*(W@v),axis=1)
            return sum(w[i:i+2048]@inner(t[i:i+2048]) for i in range(0,len(w),2048))/Z
        errors=[abs(compute(*p)/float(exact[p].real.mid())-1)for p in shapes]
        print(h,n,max(errors),shapes[np.argmax(errors)],np.median(errors),flush=True)
        res.append(dict(n=n,relative=errors))
    (root/'results/v18direct.json').write_text(json.dumps(dict(h=h,shapes=shapes,tests=res))+'\n')
if __name__=='__main__':run()
