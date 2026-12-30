"""Kummer recurrence for three ordinary legs; polynomial check of the spurious last slot."""
from functools import lru_cache
from itertools import product
from v20jpent_kummer import proj,gamma,kum,larget,L,shiftx,sumx,dimension,b
from v20rmv_scalar import Ctx,prod,Poly
def check7(T):
    vals=[(p,v) for (p,j),v in T.items()if j==7]
    if not vals:return
    den=Poly([1])
    for p,v in vals:den=den*(v.v//den.gcd(v.v))
    low=tuple(map(min,zip(*(p for p,v in vals))))
    ctx=Ctx.get(('r','y','b'))
    r,y,B=ctx.gens();x=1-r-y
    X=(r,y,x,1-r,1-y,1-x)
    total=ctx.constant(0)
    for p,v in vals:
        C=v.u*(den//v.v)
        c=ctx.from_dict({(0,0,k):a for k,a in enumerate(C.coeffs())if a})
        total+=c*prod(z**(i-j)for i,j,z in zip(p,low,X))
    assert not total
@lru_cache(None)
def angular(j,g,ns):
    assert g==0
    sh=proj(j);k=2+sum(ns)
    num=((1,1),)+tuple((1+n,1+A)for n,A in zip(ns,sh))+((1,1),)
    v,G=gamma(num,((1,1),)*3)
    v*=dimension(0)/b
    if k<=0:
        for u in range(1,1-k):v*=-u
    else:
        for u in range(1,k):v/=u
    T=[]
    for ((c,i),x),((d,l),y),((e,m),z) in product(*(kum(a,n,0).items()for a,n in zip(sh,ns))):
        n=c+d+e+1
        idx=4*i+2*l+m
        f=x*y*z*v
        if k<=0:row=larget(j,n,idx);f*=b
        else:row=L(j,n,idx)
        T.append(shiftx(row,(c,d,e,0,0,0),f))
    w=sumx(*T)
    check7(w)
    return {key:q for key,q in w.items()if key[1]!=7},G
