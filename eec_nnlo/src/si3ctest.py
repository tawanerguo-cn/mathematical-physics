"""Pointwise unexpanded kernel vs symmetrized small-z expansion at z=1e-18."""
from si3const import *
from si3precision import reference
from mpmath import mp
mp.dps=70
M=read()
D=const(M)
E,F=logs(M)
def numbers(x,y):
 r=x+y;u=1-x;t=1-y;v=1-r
 vals={k:mp.log(j) for k,j in zip('rxyutv',(r,x,y,u,t,v))}
 vals.update({'I':mp.polylog(2,r),'U':mp.polylog(2,x)-mp.polylog(2,y/u),'T':mp.polylog(2,y)-mp.polylog(2,x/t)})
 def fromexp(d):return sum(mp.mpf(str(f.evalf(66,subs={X:x,A:r})))*mp.fprod(vals[z] for z in k) for k,f in d.items())
 l=mp.log(mp.mpf('1e-18'))
 val=reference(M,'1e-18',str(x/r),str(r))*(x*y)**2/2
 return val,fromexp(E)*l**2+fromexp(F)*l+fromexp(D)
for x,y in [('.22','.22'),('.32','.11'),('.2','.67')]:
 x,y=map(mp.mpf,(x,y))
 a,b=numbers(x,y);c,d=numbers(y,x)
 print(mp.nstr((a+c)/2,18),mp.nstr((b+d)/2,18),mp.nstr((a+c-b-d)/2,18))
 assert abs((a+c-b-d)/2)<mp.mpf("1e-12")
