"""All polynomial angular moments of independent detector triples.
Both orientations use the 48/64-component transport of v20jetind.
"""
from v20rfdbl import *
from flint import fmpq_series as Rat,fmpq_mpoly_ctx as Ring,ctx
from itertools import product
from math import comb,factorial
from v20jetind_reduce import reduce_all,cap
from v20jetind_exact import periods,N as order,O,transport,decode,mul,gamma_ratio
ctx.cap=max(ctx.cap,cap)
def zero():return Rat([],prec=cap)
one=Rat([1],prec=cap);b=Rat([0,1],prec=cap)
def rise(a,n):
    r=one
    for j in range(n):r=r*(a+j)
    return r

@lru_cache(None)
def leg(d,e):
    """Returns (component, exponent t,Y,R,1+R,R+A) -> coefficient."""
    assert min(d,e)>=-1 and (d>=0 or e>=0)
    if d==-1 and e==0:return {(-1,0,-1,0,0,-1):one}
    if e==-1 and d==0:return {(1,-1,0,0,0,-1):one}
    if d==0 or d==-1:
        return {(-i,y,x,r,a,g):v for (i,x,y,r,a,g),v in leg(e,d).items()} if e else {(0,0,0,-1,0,0):-one}
    R=defaultdict(zero)
    if e==0:
        # After shifting the massive pole, (u-Y e)^2=-mu modulo scaleless integrals.
        for j in range(d//2+1):
            C=Q(factorial(d),factorial(d-2*j)*factorial(j))/rise(1+b,j)
            for l in range(d-2*j+1):
                k=l+j
                R[0,k,2*d-k,-1-k,k,0]+=C*((-1)**(k+1)*comb(d-2*j,l))
    else:
        for (i,x,y,r,a,g),v in leg(d-1,e).items():R[i,x,y+1,r-1,a,g]-=v
        for (i,x,y,r,a,g),v in leg(d-1,e+1).items():R[i,x-1,y+1,r,a,g]-=v
    return {k:v for k,v in R.items()if v.coeffs()}

@lru_cache(None)
def pair_power(m):
    ring=Ring.get(tuple("ACBD"))
    a,c,e,f=ring.gens()
    u=(1+a-c)/2;v=(1+e-f)/2
    L=a+e-2*u*v
    H=4*(a-u*u)*(e-v*v)
    out=defaultdict(zero)
    # In transverse dimension 2h-1 the even moment is (1/2)_j/(h-1/2)_j.
    for j in range(m//2+1):
        p=comb(m,2*j)*rise(Q(1,2),j)/rise(b+Q(1,2),j)
        for k,q in (L**(m-2*j)*H**j).terms():
            out[tuple(map(int,k))]+=p*q
    return {k:v for k,v in out.items()if v.coeffs()}

@lru_cache(None)
def angular_moment(D):
    a,e,c,f,m=D
    out=defaultdict(zero)
    for (i,j,k,l),y in pair_power(m).items():
        for ((u,x,z,r,g,h),p),((v,X,Y,s,w,t),q) in product(leg(a+i,c+j).items(),leg(e+k,f+l).items()):
            out[u,v,x+X,z+Y,r,g,h,s,w,t]+=p*q*y
    return {k:v for k,v in out.items()if v.coeffs()}

def angular(T,keep_j=False):
    out=defaultdict(zero)
    for kind,I,J,c,k,X,D,z in T:
        assert I==(7,11)
        a,d,r,s=X
        wt=Rat([0]*k+[z],prec=cap)
        sig=(kind,)+J if keep_j else (kind,)
        for (i,j,u,v,A,B,C,E,F,G),p in angular_moment(D).items():
            m,n=a+2+u,d+2+v
            if i<0 or (not i and j<0):m,n=n,m;i,j=-i,-j
            key=(m,n,r+1+A,B-J.count(7),C,s+1+E,F-J.count(11),G,-5+degree(I,J,X))
            out[j<0,(sig,c),2*i+abs(j),key]+=wt*p
    return {k:v for k,v in out.items()if v.coeffs()}

def integrate(raw):
    G=periods(order)
    total=defaultdict(lambda:[O]*(order+1))
    for opp in [True,False]:
        R=transport(opp,G,raw)
        d=len(R[0][0])
        for side,J,c,i,poly in raw:
            if side!=opp:continue
            r,z=divmod(i,d)
            for j,v in enumerate(poly):
                if Q(v):
                    for k in range(order+1-j):
                        total[tuple(J),c][j+k]+=R[r][k][z]*Q(v)
    pref=mul(gamma_ratio((-1,-1),(1,)),[8*(-1)**k for k in range(order+1)])
    return [dict(label=J,color=colors[c],b={str(i-5):str(x)for i,x in enumerate(mul([decode(v)for v in row],pref))if x})
            for (J,c),row in sorted(total.items())]

def run(N,redo=False):
    tag='ind_rows'
    t=monotonic()
    if redo or not filename(N,tag).exists():
        T=angular(rows(N,'ind'),keep_j=(N==0))
        print('angular',len(T),round(monotonic()-t,2),flush=True)
        A=reduce_all(T,verbose=True)
        raw=[(o,J,c,k,list(map(str,v.coeffs())))for (o,J,c,k),v in sorted(A.items())]
        save(N,tag,raw)
    else:raw=load(N,tag)
    print('raw',len(raw),round(monotonic()-t,2),flush=True)
    V=integrate(raw)
    for row in V:print(row['label'],row['color'],row['b'].get('-3','0'),flush=True)
    save(N,'ind',V)
    print('integrated',round(monotonic()-t,2),flush=True)

if __name__=='__main__':
    import sys
    run(int(sys.argv[1])if len(sys.argv)>1 else 1,'redo'in sys.argv)

