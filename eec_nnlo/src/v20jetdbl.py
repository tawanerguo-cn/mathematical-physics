"""K3q;4 with independent detector triples plus full mass. One massless pole at most."""
from v20jet4 import series,Q,Poly,results,colors
from flint import fmpq_mpoly_ctx as Ctx,fmpq_series as Rat,ctx
from itertools import product
from functools import lru_cache
from collections import defaultdict,Counter
from math import comb,factorial,prod
cap=8;ctx.cap=max(ctx.cap,cap)
def zero():return Rat([],prec=cap)
one=Rat([1],prec=cap);b=Rat([0,1],prec=cap);h=1+b
def rf(P,i):return prod((P+j for j in range(i)),start=one) if i>=0 else 1/prod((P-j for j in range(1,1-i)),start=one)

def read():
    T={}
    for I,J,P in series():
        if I not in ([7,11,15],[7,11,15,15]):continue
        T[I.count(15),tuple(J)]=P
    return T

def selected(c,j,X,D,v):
    x,y,r,s=X;a,d,e,f,m=D
    if min(D)<0:
        if sum(t<0 for t in D)!=1 or min(D)<-1 or m<0:return
        if min(a,e)<0:
            r,s=s,r;a,d=d,a;e,f=f,e
            j=tuple(11 if k==7 else 7 for k in j)
        if d<0:x,y=y,x;a,e=e,a;d,f=f,d
        assert f==-1
    return (c,tuple(sorted(j)),(x,y,r,s),(a,d,e,f,m))

P=Ctx.get(('p','r','w','Q','D','f','g','v'))
p,r,w,Z,D,f,g,v=P.gens()
Ds=[r+D+w*w*Z+2*w*f+2*r*(g+w*v),r+Z+2*r*v,
    p+D+w*w*Z+2*w*f-2*(g+w*v),p+Z-2*v,
    D+(1-w)**2*Z+2*(w-1)*f]

@lru_cache(None)
def contract(row):
    at=prod(z**max(0,d)for z,d in zip(Ds,row))
    pole=int(row[3]==-1)
    tmp=defaultdict(zero)
    for deg,a in at.terms():
        P,r0,j,q,d,i,m,l=map(int,deg)
        if (i+m)%2:continue
        n=(i+m)//2
        for k in range(i%2,min(i,m)+1,2):
            # average over the direction of the first vector y
            z=(i-k)//2;t=(m-k)//2
            coeff=a*Q(factorial(i)*factorial(m),2**(z+t+n)*factorial(z)*factorial(t)*factorial(k))/rf(h,n)
            tmp[P-r0+t,j,q+z,d+n,l+k]+=coeff
    out=defaultdict(zero)
    for (pp,j,q,d,m),a in tmp.items():
        if not a.coeffs():continue
        # v=(Q+p-E)/2. Isolate the single negative power of E.
        # v^m/E = (Q+p)/2 * v^(m-1)/E - v^(m-1)/2.
        if pole:
            for k in range(m+1):
                out[pp+k,j,q+m-k,d,1]+=a*Q(comb(m,k),2**m)
        for n in (range(m) if pole else [m]):
            if n%2:continue
            k=n//2
            coeff=a*Q(factorial(n),4**k*factorial(k))/rf(h,k)
            if pole:
                m0=m-1-n
                for s in range(m0+1):
                    out[pp+s+k,j,q+m0-s+k,d,0]-=coeff*Q(comb(m0,s),2**(m-n))
            else:out[pp+k,j,q+k,d,0]+=coeff
    return {k:v for k,v in out.items()if v.coeffs()}

@lru_cache(None)
def pref(d,k):
    # b k B(h+d,k+1-h-d) / (Gamma(1+b) Gamma(1-b))
    z=k-d-1
    b0=b*rf(1-b,z)if z>=0 else -rf(-b,z+1) if z==-1 else -1/prod((-b-i for i in range(1,-z)),start=one)
    return b0*rf(h,d)/factorial(k-1)

def mix(T,cols=(4,)):
    out=defaultdict(zero);cnt=Counter()
    for (k,J),R in T.items():
        for c,i,X,row,a,d0 in R:
            if c not in cols:continue
            key=selected(c,J,X,row,1)
            cnt[k,J,c,key is not None]+=1
            if key is None:continue
            _,j,(x,y,r,s),D=key
            f=Rat([0]*i+[Q(a,d0)],prec=cap);p0=sum(D)-k
            for (u,l,q,d,pole),v in contract(D).items():
                A=3+x+p0+u;B=6+x+y+2*p0
                # exponents for R,S,1+R,1+S,W,1+W,Z,1+wQ,Q
                E=(r-d,s+1+l,-j.count(7),-k-1-j.count(11)-l,k-1+l,-k-1-l,d-k,d-k,q)
                out[(k,J,c),E,A,B,pole]+=v*f*pref(d,k)
    return {k:v for k,v in out.items()if v.coeffs()},cnt

if __name__=='__main__':
    T=read()
    for C in [(4,),(0,1,2)]:
        U,L=mix(T,C)
        print(C,len(U),L,flush=True)
        print('powers',[(min(x),max(x))for x in zip(*(E for K,E,A,B,j in U))])
        print(sorted({(A,B)for K,E,A,B,j in U if j}))

# J_{ij} denotes A=i+1,D=j in the shifted Cauchy transform.
@lru_cache(None)
def mass(i,j):
    return rf(4*b+1,i-1)*rf(4*b+1,j-i-1)/rf(8*b+1,j-1)*(2*b) if i and j!=i else (
        rf(4*b+1,j-1)/rf(8*b+1,j-1)/2 if j else one)
@lru_cache(None)
def J(A,D):
    i=A-1;j=D
    assert j>=i>=-1
    if (i,j)==(0,0):return {(1,0,0):one}
    if (i,j)==(-1,0):return {(2,-1,0):one}
    out=defaultdict(zero)
    def add(F,p=one,k=0,l=0):
        for (v,u,w),a in F.items():out[v,u+k,w+l]+=a*p
    if i>0:
        add(J(i,j-1));add(J(i,j),-one)
    elif i<0:
        add(J(0,j-1));add(J(1,j),-one)
    else:
        u=1/(j-1+8*b)if j>1 else None
        a,c,d=((j-1+3*b)*u,3*b*u,b*u)if j>1 else (one*Q(3,8),one*Q(3,8),one*Q(1,8))
        add(J(1,j-1),a,0,-1);add(J(0,j-1),c,1,-1)
        out[0,0,-1]+=d*mass(0,j-1)
    return {k:v for k,v in out.items()if v.coeffs()}

def projected(T,col=4):
    rows,cnt=mix(T,(col,))
    data=defaultdict(zero)
    for (K,E,A,B,pole),w in rows.items():
        L=J(A,B)if pole else {(0,0,0):mass(A,B)}
        r,s,a,c,u,v,m,n,q=E
        for (i,p,l),z in L.items():
            # R,S,1+R,1+S,W,1+W,Zraw,1+wQ raw,Q,1+Q
            ex=(r,s,a,c+1-m-n,u,v-m-n,m,n,q+p,l)
            data[K,ex,i]+=w*z
    return {k:v for k,v in data.items()if v.coeffs()},cnt
