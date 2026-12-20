"""FLINT check of the vanishing eighth Kummer mode of the physical simplex."""
from v20jpent_kummer import *
from flint import fmpq_mpoly_ctx
C=fmpq_mpoly_ctx.get(('x','z','b'))
x,z,B=C.gens()
vars0=(x,z,1-x-z,1-x,1-z,x+z)
@lru_cache(None)
def basis(pw):
    return prod((v**n for v,n in zip(vars0,pw)if n),start=C.constant(1))
def check_eighth(y):
    from flint import fmpq_poly as Poly
    low=tuple(map(min,zip(*y)))
    D=Poly([1])
    for v in y.values():D=D*(v.v//D.gcd(v.v))
    T=C.constant(0)
    for w,v in y.items():
        P=(D//v.v)*v.u
        Z=C.from_dict({(0,0,k):a for k,a in enumerate(P.coeffs())if a})
        T+=Z*basis(tuple(i-j for i,j in zip(w,low)))
    assert not T
@lru_cache(None)
def angular(j,g,ns):
    h=1-g;sh=proj(j)
    k=2*h+sum(ns)
    num=((h,1),)+tuple((h+n,1+A)for n,A in zip(ns,sh))+((1,1),)
    den=((h,1),)*3
    v,G=gamma(num,den)
    v*=dimension(g)/b
    if k<=0:
        for u in range(1,1-k):v*=-u
    else:
        for u in range(1,k):v/=u
    src=[kum(a,n,g)for a,n in zip(sh,ns)]
    out={}
    for ((c,i),z0),((d,l),z1),((e,m0),z2) in product(*(t.items()for t in src)):
        z=z0*z1*z2
        vector=(c-g,d-g,e-g,0,0,0);n=c+d+e+h;idx=4*i+2*l+m0
        if k<=0:row=larget(j,n,idx);z*=b
        else:row=L(j,n,idx)
        z*=v
        for (w,i0),a in row.items():put(out,(add(w,vector),i0),z*a)
    y={w:a for (w,i),a in out.items()if i==7 and a}
    if y:check_eighth(y)
    return {(w,i):a for (w,i),a in out.items()if i!=7 and a},G


