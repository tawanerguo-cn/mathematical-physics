"""Generalized Gaussian rule on [0,1] for x^k log(x)^j.
Positive solution continued from the ordinary Gauss--Legendre rule.
"""
from mpmath import mp
from functools import lru_cache
import numpy as np
@lru_cache(None)
def rule(n,mode='b'):
    if mode=='a':exps=[0,0]+list(range(2*n-2))
    elif mode=='b':exps=sorted([0,0,1]+list(range(2*n-3)))
    elif mode=='c':exps=sorted([0,0,1,1]+list(range(2*n-4)))
    elif mode=='d':exps=sorted([0]+list(range(2*n-1)))
    else:raise ValueError(mode)
    with mp.workdps(52):
        t,g=mp.gauss_quadrature(n,'legendre')
        x,w=[(q+1)/2 for q in t],[q/2 for q in g]
        ts=[mp.mpf(i)/12 for i in range(1,12)]+[mp.mpf(k)/100 for k in (95,98,99,100)]
        for d in ts:
            for nit in range(32):
                A=mp.matrix(2*n);err=mp.matrix(2*n,1)
                L=list(map(mp.log,x))
                for k,b in enumerate(exps):
                    c=(1-d)*k+d*b
                    j=exps[:k].count(b) if d==1 else 0
                    v=(-1)**j*mp.factorial(j)/(1+c)**(j+1)
                    for i,(t,u,l) in enumerate(zip(x,w,L)):
                        f=t**c*l**j
                        A[k,i]=f
                        A[k,n+i]=(c+j/l)*u*f/t
                        v-=u*f
                    err[k]=v
                if mp.norm(err,mp.inf)<mp.mpf('1e-39'):break
                z=mp.lu_solve(A,err)
                r=1
                while any(x[i]+r*z[i+n]<=0 or x[i]+r*z[i+n]>=1 or w[i]+r*z[i]<=0 for i in range(n)):
                    r/=2
                    if r<1e-8:raise ValueError((n,mode,d,nit))
                x=[t+r*z[n+i] for i,t in enumerate(x)]
                w=[t+r*z[i] for i,t in enumerate(w)]
            else:raise ArithmeticError((n,mode,d))
        assert all(0<k<1 for k in x+w)
        return np.array(list(map(float,x))),np.array(list(map(float,w)))
if __name__=='__main__':
    import sys
    for arg in sys.argv[1:]:
        x,w=rule(int(arg[0]),arg[1])
        print(arg,x,w,flush=True)

