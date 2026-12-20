"""Sum the uncontracted rational numerators on both physical hyperplanes. Here d tracks the powers of b."""
from v20jpent_full import *
import sympy as s
def project(t,mode):
    if mode==0:return substitute(t,{0:1-f,1:const(0),3:1-y-r,6:y+r,7:1-y,8:1-r})
    if mode==1:return substitute(t,{1:1-f-p,3:1-y-r,6:y+r,7:1-y,8:1-r})
    if mode==2:return substitute(t,{1:1-f-p,3:1-v,4:v-r,7:1-v+r,8:1-r})
def pq(a):return s.sympify(str(a).replace('^','**'))
def together0(m,mode=1):
    if not m:return s.S.Zero
    lo=tuple(min(0,min(k))for k in zip(*m))
    V=const(0)
    for a,t in m.items():
        z=prod(w**(k-l)for w,k,l in zip(ctx.gens(),a,lo))
        assert not t.v.degree()
        u=sum(d**i*v for i,v in enumerate(t.u.coeffs()))/t.v[0]
        V+=z*u
    Z=prod(w**(-k)for w,k in zip(ctx.gens(),lo))
    A=project(V,mode);Z=project(Z,mode)
    g=A.gcd(Z);A=A//g;Z=Z//g
    return pq(A)/pq(Z)
def full0(det,c):
    D=defaultdict(R)
    for z,E in families():
        if c==z:
            for a,t in primitive(c,E,det)[1].items():D[a]+=t
    return {a:t for a,t in D.items()if t}

