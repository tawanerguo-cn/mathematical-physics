"""Use t,u as actual coordinates when multiplying energy denominators."""
from collections import defaultdict
from functools import lru_cache
from v20r11low_angular import angular
from v20rmv_scalar import Ctx,Poly,Q,prod
from v20rvjet_rat import R,norm,combine,put
from v20jreik import mapx,add
ctx=Ctx.get(('t','u','b'))
t,u,B=ctx.gens()
factors=(t,1-t,u,1-u,1-t*u,1-t+t*u)
@lru_cache(4096)
def monomial(p):
    return prod(x**n for x,n in zip(factors,p)if n)
def shift(p,m):return tuple(x-y for x,y in zip(p,m))
def convert(c):
    return ctx.from_dict({(0,0,i):w for i,w in enumerate(c.coeffs())if w})
def pack(rows):
    lo=tuple(map(min,zip(*rows)))
    den=Poly([1])
    for c in rows.values():den*=c.v//den.gcd(c.v)
    data=ctx.constant(0)
    for p,v in rows.items():
        data+=monomial(shift(p,lo))*convert(v.u*(den//v.v))
    return lo,den,data
def plus(a,b):
    p,v,x=a;q,w,y=b
    mn=tuple(map(min,zip(p,q)));h=v.gcd(w)
    return mn,v*(w//h),x*monomial(shift(p,mn))*convert(w//h)+y*monomial(shift(q,mn))*convert(v//h)
def unpack(p,d,T):
    if not T:return
    p=list(p)
    for i in (1,3,4,5):
        while p[i]<0:
            quot,rem=divmod(T,factors[i])
            if rem:break
            T=quot;p[i]+=1
    C=defaultdict(Poly)
    for (i,j,k),w in T.terms():C[int(i),int(j)][int(k)]=w
    for (i,j),v in C.items():
        yield add(p,(i,0,j,0,0,0)),R(v,d)
@lru_cache(None)
def angle(j,ns):
    M,G=angular(j,0,ns)
    parts=defaultdict(dict)
    for (dx,k),v in M.items():
        t,*w=mapx(dx)
        parts[k][(t-1,*w)]=v
    return [(k,pack(t))for k,t in parts.items()],G
def multiply(pre,j,top):
    P=defaultdict(dict)
    for (ns,ex,i,L),v in pre.items():
        if v:P[ns,i,L][mapx(ex)]=v
    n,H=norm()
    out={};d=3 if top==15 else 2
    for (ns,i,L),T in P.items():
        v,G=angle(j,ns)
        if not v:continue
        p,g,U=pack(T)
        if not U:continue
        gamma=combine(H,L,G)
        for k,(q,h,V) in v:
            key=k*d+i,gamma
            row=(add(p,q),g*h,U*V)
            out[key]=plus(out[key],row) if key in out else row
    ans={}
    for (i,reg),row in out.items():
        for pw,v in unpack(*row):
            put(ans,(pw,i,reg),v*n)
    return {k:v for k,v in ans.items()if v}
