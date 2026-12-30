"""Original detector-frame checks. No use of rest-frame phase space on
the reference side: shift the two quadratic forms and do the radial integrals.
"""
from collections import defaultdict
from functools import lru_cache
import json
from math import prod
import numpy as np
from scipy.special import gamma,beta,hyp2f1,roots_jacobi
import sympy as sy
from flint import fmpq as Q,acb as C,ctx
from v20jetsquare_reduce import Reduction,groups,results
from v20jetsquare_numeric import functions,factor

A,L,r,R,E,U,W,eU,eW,UW=sy.symbols('A L r R E U W eU eW UW')
def norm2(x,y,z):return x*x+y*y*U+z*z*W+2*x*y*eU+2*x*z*eW+2*y*z*UW
@lru_cache(None)
def moment(kind,D,h):
    if kind==7:
        assert min(D)>=0 and sum(D)<=3
        d=(norm2(A,1,0),norm2(A,r,1),norm2(-L,1,0),norm2(-L,r,1),norm2(0,-R,1))
        p=prod(v**n for v,n in zip(d,D))
    else:
        assert D[0]==D[1]==0 and 0<=D[2]+D[3]<=2
        p=norm2(-E,1,L)**D[2]*norm2(-E,1,-A)**D[3]
    out=defaultdict(float)
    for (a,l,x,y,g,i,j,m,n,k),t in sy.Poly(p,A,L,r,R,E,U,W,eU,eW,UW).terms():
        if (m+k)%2 or (n+k)%2:continue
        assert m+n+k<=2 or (m,n,k)==(1,1,1)
        out[a,l,x,y,g,i+(m+k)//2,j+(n+k)//2]+=float(t)/(2*h)**((m+n+k+1)//2)
    return out

def const(h):
    return 8*np.exp(-3*np.euler_gamma*(h-1))/(h*gamma(h)**3)
def direct7(n,J,X,D,b):
    # u=A e+U and v=A e+rU+W.  x0/s=L(1-r), x1/s=A(1-r).
    h=1+b;v=0
    for (a,l,x,y,g,i,j),c in moment(7,D,h).items():
        assert not g
        k=n+2-h-j;z=h+i-k
        t=gamma(h+j)*gamma(n-h-j)*gamma(h+i)*gamma(k-h-i)/(gamma(n)*gamma(k))
        t*=beta(4+6*b-n+sum(X[:3])-J,1+b+X[3]-j)
        t*=beta(3+2*b+X[1]+a+z,3+2*b+X[0]+l+z)
        t*=beta(1+b+X[2]+x-i,6+4*b+X[0]+X[1]+y-k)
        v+=c*t
    return v*const(h)

def quadrature(a,d,n):
    u,w=roots_jacobi(n,d-1,a-1)
    return (u+1)/2,w*2**(1-a-d)
def direct13(n,J,X,D,b,N):
    # A single Feynman parameter ell combines F13 and F15. The shifted
    # centroid and W=u-v are independent Jacobi directions. The centroid's
    # longitudinal fraction is integrated analytically by one 2F1.
    h=1+b;v=0
    for (a,l,x,y,g,i,j),c in moment(13,D,h).items():
        j+=D[4]
        assert not x and not y
        k=n-1-3*b-g-2*i-j
        m=2+b+X[0]-i-k;d=2+2*b+X[2]+X[3]-i-j
        ell,wl=quadrature(2*b+i+j,2,N)
        w,ww=quadrature(3+4*b+X[1]-n+i+j,3+6*b-n+sum(X)-X[1]-J,N)
        u=1-np.outer(w,ell)
        z=ww@(u**g*hyp2f1(-k,d,m+d,u))@wl
        t=gamma(h+i)*gamma(h+j)*gamma(n-2*b-i-j)/gamma(n)
        t*=beta(1+b+X[2]+a-j,1+b+X[3]+l-j)*beta(m,d)
        v+=c*t*z
    return v*const(h)

def run():
    ctx.prec=300
    checks=[]
    for kind,p in [(7,Q(3,17)),(13,Q(11,17))]:
        obj=Reduction(point=p);F=functions(C(p),195)
        for i,I,J,T in groups():
            if I[0]!=kind:continue
            samples=defaultdict(list)
            for _,_,X,D,_,_ in T:
                if not any(D):tag='scalar'
                elif kind==7 and min(D)>=0:tag='v'+str(D[1]+D[3]+D[4])
                elif kind==13 and D[0]==D[1]==0:tag='M%dN%d'%(D[4],D[2]+D[3])
                else:continue
                samples[tag].append((tuple(D),tuple(X)))
            for key,tab in sorted(samples.items()):
                D,X=max(tab,key=lambda a:(sum(a[0]),a[1][0],a[1][1],a))
                R=obj.assemble(i,I,J,[[3,0,X,D,1,1]])
                val=sum((C(t)*F[kind][j,0]*(1 if k==-1 else F[0][k][l,0])for (c,j,k,l),t in R.items()),C(0))*factor(kind,C(p))
                v=float(val.real)
                args=(len(I)-2,len(J),X,D,float(p))
                if kind==7:ref=[direct7(*args)]
                else:ref=[direct13(*args,n)for n in (24,48,96)]
                error=[float(abs(a-v)/max(abs(a),abs(v)))for a in ref]
                print(i,key,X,D,v,ref[-1],error)
                checks.append(dict(i=i,tag=key,X=X,D=D,b=str(p),canonical=v,original=ref,relative=error))
    out=dict(scope='Raw angular monomials at continuing dimensions. Normalization included; row coefficient set to one.',
             jacobi_order=[24,48,96],cases=checks)
    (results/'v20jetsquare_check.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':run()
