"""Check against a direct fraction integral after the two angular integrals.
The angular bubbles are continued meromorphically before the real-fraction check.
"""
import json
from functools import lru_cache
from collections import defaultdict
from math import gamma,exp
import numpy as np
from scipy.special import roots_legendre,roots_jacobi,hyp2f1
from v20jetone_reduce import compile_rows,reduce_one
from v20jetone import groups,results,Q
from v20jetone_numeric import C,ctx,trial

def exact_rows(b):
    out=[]
    for arg,t in compile_rows(point=b).items():
        W=reduce_one(arg,t,point=b)
        for ((i,c),j,k),v in W.items():out.append((i,c,arg,j,k,[str(v)]))
    return out
def gauss(n):
    z,t=roots_legendre(n)
    p=(1+z)/2;q=(1-z)/2
    den=p**2+q**2
    return p**2/den,q**2/den,t*p*q/den**2

def direct(b,n):
    h=1+b
    u,U,t=gauss(n)
    x=(u[:,None]*U[None,:]).ravel()
    y=(U[:,None]*U[None,:]).ravel()
    r=np.broadcast_to(u[None,:],(n,n)).ravel()
    dx=(t[:,None]*t[None,:]*U[None,:]).ravel()
    lam=r*(x+y);mu=x*y/(r*(x+y)**2)
    @lru_cache(None)
    def pole(m,flip):
        X,Y=(y,x)if flip else (x,y)
        C0=Y*(X+r)/(r*(X+Y))
        z=Y*r/((X+Y)*(X+r))
        if m==0:return gamma(h)*gamma(1-h)*mu**(h-1)/lam
        return gamma(1+m-h)*gamma(h-m)*C0**(h-m-1)*hyp2f1(1+m-h,h-m,h,z)/lam
    @lru_cache(None)
    def ang(d,e):
        if not e:return pole(-d,False)
        if not d:return pole(-e,True)
        if e==1:return -(x/r*ang(d,0)+x/y*ang(d+1,0))
        assert d==e==-1
        bubble=gamma(h)*gamma(2-h)*gamma(h-1)**2/gamma(2*h-2)
        return (bubble-x*r*ang(0,-1)-y*r*ang(-1,0))/(x*y)
    @lru_cache(None)
    def bubble(l):
        return gamma(h)*gamma(l-2*b)*gamma(1+2*b-l)*gamma(b)/(gamma(l-b)*gamma(1+3*b-l))
    @lru_cache(None)
    def pair(d,e,f,l):
        t=ang(d,e)
        if not f:return t*bubble(l)
        assert f==1
        v=ang(d+1,e);w=ang(d,e+1)
        return (bubble(l)*(t-v+w)+bubble(l-1)*(v+w-t))/2
    @lru_cache(None)
    def outer(J,m):
        k=len(set(J)-{5,13})
        a=6*b+2+k-m;d=2*b+3+m
        s,g=roots_jacobi(n,d-1,a-1)
        y0=(s+1)/2
        weight=g/2**(a+d-1)
        result=np.zeros_like(x)
        for p,q in zip(y0,weight):
            h0=1
            for j in J:
                if j==5:h0=h0*(x+r)
                elif j==6:h0=h0*(1-p*(x+r))
                elif j==7:h0=h0*(1-p*r)
                elif j==14:h0=h0*(1-p*x)
                else:assert j==13
            result+=q/h0
        return result
    measure=8*exp(-3*b*np.euler_gamma)/(h*gamma(h)**3)*dx*(x*y*r)**(2*h-1)*x
    @lru_cache(None)
    def component(J,X,D):
        a,w,c,s=X
        U,V,E,F,m=D
        if F==-1:
            c,s=s,c;U,V=V,U;E,F=F,E
        assert E==-1
        return np.sum(measure*x**a*y**c*r**s*outer(J,w)*pair(V,m,F,-U-V-m))
    total=defaultdict(float)
    for i,I,J,P,T in groups():
        for c,k,X,D,p,q in T:total[i,c]+=component(tuple(J),tuple(X),tuple(D))*b**k*p/q
    return total

def run():
    ctx.prec=390
    b=Q(41,17);rows=exact_rows(b)
    ref=trial(C(b),234,rows)
    result={};data={}
    for n in [24,48,80]:
        x=direct(float(C(b).real),n)
        out=[]
        for key,v in x.items():
            r=float(ref[key].real.mid()) if key in ref else 0.
            out.append((abs(v-r)/max(1.e-32,abs(r)),*key,v,r))
        result[n]=sorted(out,reverse=True)
        print(n,result[n][:4],flush=True)
    (results/'v20jetone_check.json').write_text(json.dumps(dict(b=str(b),scope='Direct x,y,r,s fraction quadrature after analytically continued angular kernels versus untruncated rational IBP plus Frobenius integration',rows='relative error,group,color,direct,analytic',values=result),indent=1)+'\n',encoding='utf8')
if __name__=='__main__':run()
