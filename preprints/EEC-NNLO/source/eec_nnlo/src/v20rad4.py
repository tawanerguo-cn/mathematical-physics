"""Four-particle Gram models at fixed detector angle. All momenta taken outgoing."""
from v20rfseven_guard import install
if __name__=='__main__':install(930)
from v20rad import *
from itertools import combinations,permutations
from math import factorial
def gram4(v):
    h,a,c,d,e,l=v
    return 4*a*c*d*e-(h*l-a*e-c*d)**2
def frames(k):
    z,x,y,u,v=arena(5).gens()
    if k==0:
        # independent s02/x, s12/y, x,y
        A=x*u;B=y*v;H=x*y*z
        vals=(H,A,x-H-A,B,y-H-B,1-x-y+H)
    elif k==1:
        A=u;B=v;H=x*y*z
        vals=(H,A,x-H-A,B,y-H-B,1-x-y+H)
    elif k==2:
        # s01=1 projective
        H=arena(5).constant(1)
        vals=(H,x,y,u,v,z*(1+x+y)*(1+u+v)-1-x-y-u-v)
    elif k==3:
        # relative angles t,v
        H=x*y*z
        vals=(H,x*u*(1-y*z),x*(1-u)*(1-y*z),y*v*(1-x*z),y*(1-v)*(1-x*z),1-x-y+H)
    elif k==4:
        # components with s02,s03 ratios
        a=1-x-y;b=1-u-v
        vals=(a*b,x*b,y*b,u*a,v*a,(x+y)*(u+v)-1+z)
    elif k in range(5,17):
        # Choose T7 as one energy channel, keeping s02 independent.
        k0=(k-5)%4
        if k0==0:X,Y=x,y
        if k0==1:X,Y=x*y,y
        if k0==2:X,Y=x,x*y
        if k0==3:X,Y=x*y,x*(1-y)
        H=z*X*Y
        a=u if k<9 else X*u if k<13 else X*(1-z*Y)*u
        W=v
        vals=(H,a,X-H-a,W-H-a,Y-W+a,1-X-Y+H)
    elif k in range(17,25):
        k0=(k-17)%4
        if k0==0:X,Y=x,y
        if k0==1:X,Y=x*y,y
        if k0==2:X,Y=x,x*y
        if k0==3:X,Y=x*y,x*(1-y)
        H=z*X*Y
        a=u if k<21 else X*u
        W=(X+Y)*v
        vals=(H,a,X-H-a,W-H-a,Y-W+a,1-X-Y+H)
    else:raise ValueError(k)
    return vals
@lru_cache(None)
def basis(k):
    v=frames(k);D={}
    for m in range(1,16):
        D[m]=sum((t for t,p in zip(v,(3,5,9,6,10,12))if m&p==p),arena(5).constant(0))
    D[16]=gram4(v)
    return D
def model(k,E,extra=()):
    D=basis(k)
    want=set(E)|{16}|set(extra)
    # Jacobian factors for finite-angle variable changes, including infinity.
    if k in (2,4,5):want.add(15)
    K=frozenset()
    for j in sorted(want):K|=factors(key(D[j]))
    return K
def poly_safe(K,i,bound=20):
    if len(K)>bound:return None
    a,b,c=cost(K,i)
    if a>6 or b>30 or c>1300:return None
    try:return project(K,i,bound)
    except Heavy:return None
def clean(K):
    return all(t in ((1,1),(1,-1),(1,1,1),(1,-1,1)) for t in roots(K))
def weight(t):return sum((i+1)**2*abs(x)for i,x in enumerate(t))
def score(T):
    return sum(weight(t)for t in T if t not in ((1,1),(1,-1),(1,1,1),(1,-1,1))),len(T),T
def paths(K,ax,bound=20):
    if not ax:
        yield (),roots(K)
        return
    for i in sorted(ax,key=lambda i:cost(K,i)):
        H=poly_safe(K,i,bound)
        if H is None:continue
        for p,t in paths(H,tuple(j for j in ax if j!=i),bound):
            yield (i,)+p,t
def find(E,ks=(0,1,2,3,4),bound=20):
    best=None
    for k in ks:
        K=model(k,E)
        for p,t in paths(K,(1,2,3,4),bound):
            if not t or score(t)[0]==0:return k,p,t
            if best is None or score(t)<score(best[-1]):best=k,p,t
    return best or (None,None,None)
def run4(cut='UV',ks=(0,1,2,3,4),ids=()):
    t0=time.monotonic();co=Counter()
    for i,(e,m,v)in enumerate(getlines('M'+cut)):
        if ids and i not in ids:continue
        k,p,t=find(e,ks)
        co[t]+=1;print(i,e,k,p,t,round(time.monotonic()-t0,2),flush=True)
    print(co)
if __name__=='__main__':
    install_check=True
    run4(ks=tuple(map(int,sys.argv[1]))if len(sys.argv)>1 else (0,1,2,3,4))

