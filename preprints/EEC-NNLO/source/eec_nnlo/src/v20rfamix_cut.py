"""Maximal cuts at J7=0 and at s=0 before logarithmic push-forward."""
from collections import defaultdict,Counter
from functools import lru_cache
from flint import fmpq as Q,fmpq_mpoly_ctx as Ring
from v20rfour import base_rows
import sympy as sy
R=Ring.get(('x','r','s','u','b'))
x,r,s,u,b=R.gens()
@lru_cache(None)
def inputs():
    return {(j,I,J):data for j,I,J,data in base_rows()if I[:2]==(7,13)}
def series(j,I,J,c,i):
    for col,k,X,D,p,q in inputs().get((j,I,J),()):
        if col!=c or D[1+3*i]!=-1:continue
        a,y,t,z=X;e,g,h,f,l=D
        m=g if i else l
        # H=sU or sZ is removed. u=r*E/y, d12=-x*(1+u)/r.
        if 7 in J:
            w=Q(p,q)*(-1)**((y+e+h)%2)
        else:
            w=Q(p,q)*(-1)**((h+m)%2)
        yield (a+h+f+(0 if i else m), t-e-h-(0 if i else m),
               z+1-f-m,e+f+m,h,k),w
def cut(j,c,i,kind):
    mode=kind=='J'
    J=(7,)if mode else ()
    data=defaultdict(Q)
    for key,w in series(j,(7,13,15),J,c,i):
        if not mode and key[2]!=-1:continue
        data[key]+=w
    data={k:v for k,v in data.items()if v}
    if not data:return R.constant(0),R.constant(1)
    low=tuple(min(0,min(l))for l in zip(*data))
    A,B,C,D,E,F=low
    assert not F
    t=1-x if mode else r
    P=sum((w*x**(a-A)*t**(h-B)*s**(m-C)*u**(n-D)*(1+u)**(p-E)*b**k
           for (a,h,m,n,p,k),w in data.items()),R.constant(0))
    Q0=x**(-A)*t**(-B)*s**(-C)*u**(-D)*(1+u)**(-E)
    g=P.gcd(Q0)
    return P//g,Q0//g
def pretty(P):
    if not P:return '0'
    c,F=P.factor()
    return str(c)+' '+str([(str(f),int(i))for f,i in F])
if __name__=='__main__':
    for kind in ('J','s'):
        for j in (3,2):
            for c in (0,1,2,4):
                for i in range(2):
                    P,D=cut(j,c,i,kind)
                    print(kind,j,c,i,pretty(P),'/',D,flush=True)
