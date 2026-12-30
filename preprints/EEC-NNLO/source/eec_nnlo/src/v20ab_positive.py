"""Homogenise angular coefficients in positive invariants A+B+m+W=1, r+h=1."""
from v20ab_regbasis import *
from flint import fmpz_mpoly_ctx
import math
R=fmpz_mpoly_ctx.get(('a','b','m','w','r','h'))
a,b,m,w,r,h=R.gens()
total=a+b+m+w
def lift(p):
    index=list(p.terms())
    d=max(sum(int(v[i]) for i in range(3)) for v,c in index)
    k=max(int(v[3]) for v,c in index)
    scale=math.lcm(*(int(c.denominator) for v,c in index))
    out=R.constant(0)
    for (i,j,l,x),c in index:
        i,j,l,x=map(int,(i,j,l,x))
        out+=int(c*scale)*a**i*b**j*m**l*r**x*total**(d-i-j-l)*(r+h)**(k-x)
    return out,d,k,scale
def inspectpp():
    for kind in ['pp','pg']:
        for key,q in rows(kind)[0].items():
            st=time.time()
            n,d,l,h0=lift(q.n)
            print(kind,key,len(n),d,l,h0,max(abs(int(c)) for v,c in n.terms()),n.degrees(),time.time()-st,flush=True)
if __name__=='__main__':inspectpp()
