"""Two Gaussian integrations for I=(7,13,15^k) with T_3^{-1} absent.
Tensors carry (state,x,1+x,C,1+C,(1+x)C+x,(1+x)C+1).
"""
from v20endFAcore import *
from flint import fmpq_series as Rat,ctx
from itertools import combinations_with_replacement
from math import factorial,comb
ctx.cap=max(ctx.cap,12)
cap=9
zero0=lambda:Rat([],prec=12)
one=Rat([1],prec=12)
b=Rat([0,1],prec=12)
h=1+b

def rf(p,k):
    return prod((p+j for j in range(k)),start=one) if k>=0 else one/prod((p-j for j in range(1,1-k)),start=one)
def clean(T):
    return {k:v for k,v in T.items() if v.coeffs()}
def addt(T,A,f=1,a=0,c=0,t=0,Y=0,u=0,v=0,V=0):
    # a=Y(t+C)/C; c=t(Y+C)/C, u=tY/C, v=Y, V=tY(1+C)/C
    for (g,x,d,l,k,m,n),z in A.items():
        T[g,x+c+t+u+V,d-2*(a+c+u+V)-t-Y-v,l-a-c-u-V,k+V,m+a,n+c]+=z*f
def state(g):return {(g,0,0,0,0,0,0):one}

@lru_cache(None)
def ang(m,e,n):
    # D^-m E^-e Q^(b-n), divided by Lambda=Gamma(1-2b)/(2b Gamma(1-b)).
    T=defaultdict(zero0)
    if e<0:
        # eliminate the E numerator
        addt(T,ang(m,e+1,n-1),v=-1)
        addt(T,ang(m,e+1,n),-1,t=1,v=-1)
        addt(T,ang(m-1,e+1,n),-1,u=1,v=-1)
    elif e and m<0:
        addt(T,ang(m+1,e,n-1),u=-1)
        addt(T,ang(m+1,e,n),-1,t=1,u=-1)
        addt(T,ang(m+1,e-1,n),-1,v=1,u=-1)
    elif m<0:
        addt(T,ang(m+1,e,n),a=-1)
        addt(T,{k:v/(n-1-b)for k,v in ang(m+1,e,n-1).items()},2*h-2*(m+1)-n+1+b,a=-1)
    elif m==e==0:
        # Gamma(n-1-2b)/Gamma(n-b)
        fac=-rf(-2*b,n-1)
        fac=fac/rf(1-b,n-1) if n>=1 else fac*rf(n-b,1-n)
        addt(T,state(0),fac,a=n-2,V=1-n)
    elif m==e==1:
        assert n>=0
        if not n:return state(3)
        addt(T,ang(1,1,n-1),t=-1)
        addt(T,ang(0,1,n),-1,t=-1,u=1)
        addt(T,ang(1,0,n),-1,t=-1,v=1)
    elif n<0:
        assert (m,e) in ((1,0),(0,1),(2,0))
        if e:
            # E=0 basis, use the radial IBP below with Q(e)=c.
            coef=(n-b)/(2*h-2*e-n+b)
            addt(T,ang(0,e-1,n+1),coef,a=1)
            addt(T,ang(0,e,n+1),-coef,c=1)
        else:
            coef=(n-b)/(2*h-2*m-n+b)
            addt(T,ang(m-1,0,n+1),coef,a=1)
            addt(T,ang(m,0,n+1),-coef)
    elif m+e==1:
        if not n:return state(1+e)
        addt(T,ang(0,0,n),a=1,c=-e)
        addt(T,ang(m,e,n-1),-(2*h-2-n+1+b)/(n-1-b),c=-e)
    else:
        assert (m,e)==(2,0)
        if n==0:
            f=b/(1-b)
            addt(T,state(0),2*b*f,a=1)
            addt(T,ang(1,0,1),f*(3*b-1),v=2)
            addt(T,ang(1,0,1),b,a=1)
        else:
            addt(T,ang(1,0,n),a=1)
            addt(T,{k:v/(n-1-b)for k,v in ang(2,0,n-1).items()},-(2*h-4-n+1+b))
    return clean(T)

@lru_cache(None)
def contract(g,f,l):
    # Integrate p3 = (Y p2+r e)/(1+r) + w. Return monomials in
    # t,Y,r,D,E,(1+r),L where L counts powers of w^2, with (h)_L.
    K=Ctx.get(('t','Y','r','D','E','L','a','z','B'))
    t,Y,r,D,E,L,a,z,B=K.gens()
    # use w'=(1+r)w; a=w'.p2, z=w'.e, B=1+r
    def sq(i,j):
        return L+i*i*D+j*j+i*j*(D+1-E)+2*i*a+2*j*z
    F=sq(Y,r)**g*sq(Y,-1)**f*sq(-t-r,r)**l
    out=defaultdict(zero0)
    for (t0,y0,r0,d,e,m,i,j,hh),coef in F.terms():
        t0,y0,r0,d,e,m,i,j=map(int,(t0,y0,r0,d,e,m,i,j))
        if (i+j)%2:continue
        q=(i+j)//2
        for k in range(i%2,min(i,j)+1,2):
            v=(i-k)//2
            w=(j-k)//2
            # Wick average of a^i z^j.  e.p2=(D+1-E)/2.
            fac=Q(factorial(i)*factorial(j),2**(q+v+w+k)*factorial(v)*factorial(w)*factorial(k))
            for p in range(k+1):
                for o in range(k+1-p):
                    num=comb(k,p)*comb(k-p,o)*(-1)**o
                    key=(t0,y0,r0,d+v+p,e+o,2*(q+m-g-f-l),q+m)
                    out[key]+=coef*fac*num*rf(h+q,m)
    return clean(out)

@lru_cache(None)
def row(k,D):
    a,g,e,f,l=D
    T=defaultdict(zero0)
    for (t0,y0,r0,d,j,q,L),v in contract(g,f,l).items():
        n=k+1-L
        assert n>=0
        gam=-one if n==0 else b*rf(1-b,n-1)
        for (i,x,p,c,z,g0,g1),w in ang(-a-d,-e-j,n).items():
            # theta=(C-r)/(R-r), R=C(1+U), r=C/(1+V)
            # d beta d theta= (1+U)(1+V)/(U+V+UV) dU dV dC / dR
            # factor G^(-1-L) mu^(1-n) S^(-1-L) (1-theta)^(n-2) C^-n
            ex=(x+t0,p-t0-y0,c+r0-n,z,g0,g1,
                n-2,1-L-n,0,-r0-q,
                1-n,q+n-L-2,-1-L,0,0,0,1-n)
            T[i,ex]+=v*w*gam
    return clean(T)

@lru_cache(None)
def groups():
    return {i:(I,J,T)for i,(I,J,T)in enumerate(series())if 60<=i<=63}

def initial_rows(index,color,include=None):
    base=index%1000
    I,J,T=groups()[63 if base==600 else base]
    if index>=1000:
        from v20endFApoleang import canceled
        T=canceled(base,color)
    k=I.count(15)
    rows=defaultdict(zero0)
    count=0
    for c,l,X,D,p,q in T:
        if c!=color or min(D[1],D[3],D[4])<0:continue
        if include and not include(D):continue
        count+=1
        w=Q(p,q)*b**l
        x,y,r,s=X
        for (i,K),z in row(k,tuple(D)).items():
            ex=list(K)
            ex[0]+=x+2
            ex[1]-=x+r+5
            ex[2]+=y+2
            ex[7]+=y+2
            ex[12]+=s+1
            ex[13]-=J.count(13)
            ex[14]-=J.count(7)
            ex[15]-=5
            rows[i,tuple(ex)]+=w*z
    return clean(rows),count

if __name__=='__main__':
    for index in range(60,64):
        R,c=initial_rows(index,4)
        print(index,c,len(R),min(v.prec for v in R.values()),flush=True)
        print([(min(x),max(x))for x in zip(*(K for i,K in R))])
