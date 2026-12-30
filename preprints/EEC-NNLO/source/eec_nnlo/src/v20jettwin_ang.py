"""Recoil-pair and beam moments.  The variables are x=X/(1-X),
r=x q Y/(1-Y), q=1-Z/(XY) with Z=s01, X=2E0, Y=2E1.
"""
from v20jet4 import series
from collections import Counter,defaultdict
from math import prod,comb,factorial
from functools import lru_cache
from time import perf_counter
from flint import fmpq_mpoly_ctx as Ctx,fmpq as Q,fmpq_poly as Poly
from v20input import results

def group(i):
    for idx,(I,J,T) in enumerate(series()):
        if idx==i:
            assert I==[13,14]
            return J,T
    raise ValueError(i)

def geo(X,D):
    a,g,j,k,l=D
    z=-1-sum(D)
    m=(1+X[0]-z-a-g,1+X[1]-z-j-k,X[2]-a-j-l,X[3]-g-k-l)
    assert min(m)>=0 and m[2]+m[3]<=3
    return z,m

def raw(index=105):
    J,T=group(index);np=3+len(J)
    ring=Ctx.get(('x','r','q','p','d','U','V','b'))
    x,r,q,p,d,U,V,b=ring.gens()
    D0=(1+x)*(q*x+r);G=4*q*(1-q)
    P=x*q*(x+r);R=r*(1+q*x);W=q*x*(1-r);Z=x*r*(1-q)
    E=P*U+R*V+W
    L=E-2*q*(x+r)*(1+x)*U;M=E-2*(1+q*x)*(q*x+r)*V
    a=1-2*p;c=1-2*d;f=2*q-1
    mean=E*G-a*(L-f*M)-c*(M-f*L)
    var=(G-a**2-c**2+2*f*a*c)*(G*E**2-L**2-M**2+2*f*L*M)
    # All four n-fractions below are multiplied by D0*2*G.
    A=2*G*x*(q*x+r)*p;B=2*G*r*(1+x)*d
    nbar=D0*2*G-A-B-mean
    @lru_cache(None)
    def nsolve(m):
        u,v,k,l=m
        S=mean**k*nbar**l
        H=ring.constant(0)
        if k>=2:H+=comb(k,2)*mean**(k-2)*nbar**l
        if l>=2:H+=comb(l,2)*mean**k*nbar**(l-2)
        if k*l:H-=k*l*mean**(k-1)*nbar**(l-1)
        return A**u*B**v*(S*(1+2*b)+var*H)
    @lru_cache(None)
    def pre(D):
        u,v,i,j,k=D;w=-1-sum(D)
        nm=2 if index==106 else 1
        assert min(u,v+1,i+1,j+1,k+nm,u+v+1,i+j+1,w)>=0
        return U**u*(1-U)**(v+1)*V**(i+1)*(1-V)**(j+1)*P**(u+v+1)*R**(i+j+1)*W**(k+nm)*Z**w
    terms=defaultdict(lambda:ring.constant(0))
    for c,j,X,D,t,g in T:
        z,m=geo(X,D)
        assert sum(m)==np
        terms[c,m]+=pre(tuple(D))*Q(t,g)*b**j
    for c in sorted({t[0]for t in T}):
        z=sum((nsolve(m)*v for (j,m),v in terms.items()if j==c),ring.constant(0))
        yield c,z
if __name__=='__main__':
    tic=perf_counter()
    for c,z in raw():
        print(c,len(z),z.degrees(),len({tuple(m[3:7])for m in z.monoms()}),round(perf_counter()-tic,2),flush=True)
        for p in (z.context().gen(0),z.context().gen(1),z.context().gen(2)):
            for x in (p,1-p):
                a=z
                for k in range(20):
                    u,v=divmod(a,x)
                    if v:break
                    a=u
                print(x,k,end=' ')
        print()
