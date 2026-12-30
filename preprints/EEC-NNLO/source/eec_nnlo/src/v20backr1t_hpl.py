"""Interior period pushforward over x and y. All constants are regular G words at one."""
from v20rfseven_guard import install,usage
if __name__=='__main__':install(885)
from v20backr1t_tensor import *
from v20vseries_half import shuffle
from v20vseries_uvint import mon as gmon,limit
from v20mzv import hpl
from fractions import Fraction as F
from collections import Counter
from functools import cache
from math import comb,factorial
endpoint=hpl(5)
ONE={(0,0,(),()):1}
def nz(T):
    return {k:x for k,x in T.items()if x}
def addY(V,T,c=1,i=0,j=0,g=(),h=()):
    for (a,d,w,z),q in T.items():
        for t,u in shuffle(w,g):
            for r,v in shuffle(z,h):
                k=i+a,j+d,t,r
                V[k]=V.get(k,0)+c*u*v*q
    return V
def plusY(*terms):
    V={}
    for T,c in terms:addY(V,T,c)
    return nz(V)
@cache
def hilbert(w):
    # Tangential H_w(y) = FP int_0^1 G_w(x) dx/(x-y).
    if not w:return {(0,0,(1,),()):1,(0,0,(0,),()):-1}
    V=Counter()
    a=w[0]
    for (i,j,g,h),u in hilbert(w[1:]).items():
        assert not i and not j
        V[0,0,(a,)+g,h]+=u
    V[0,0,(a,),w]-=1
    V[0,0,(1,),w]+=1
    V[0,0,(),(0,)+w]+=1
    if not any(w) and len(w)%2:V[0,0,(),w+(1,)]-=2
    return nz(V)
@cache
def hilbertN(w,n):
    if n==1:return hilbert(w)
    T=Counter()
    for (i,j,g,h),q in hilbertN(w,n-1).items():
        v=q*F(1,n-1)
        if i:T[i-1,j,g,h]+=i*v
        if j:T[i,j-1,g,h]-=j*v
        if g:
            if g[0]:T[i,j-1,g[1:],h]-=v
            else:T[i-1,j,g[1:],h]+=v
    return nz(T)
@cache
def pfX(p,q,k):
    """x^p (1-x)^q/(x-y)^k to (x-a)^n y^i(1-y)^j. a=2 is y."""
    V=Counter()
    def inc(a,b,h,t=1,i=0,j=0):
        for (z,n,u,v),w in pfX(a,b,h).items():V[z,n,u+i,v+j]+=w*t
    if p<0 and q<0:inc(p+1,q,k);inc(p,q+1,k)
    elif q>0:inc(p,q-1,k);inc(p+1,q-1,k,-1)
    elif p>0 and q<0:inc(p-1,q,k);inc(p-1,q+1,k,-1)
    elif k and p<0:inc(p+1,q,k,1,-1);inc(p,q,k-1,-1,-1)
    elif k and q<0:inc(p,q+1,k,1,0,-1);inc(p,q,k-1,1,0,-1)
    elif k and p>0:inc(p-1,q,k-1);inc(p-1,q,k,1,1)
    elif k:V[2,-k,0,0]=1
    elif q:V[1,q,0,0]=(-1)**abs(q)
    else:V[0,p,0,0]=1
    return nz(V)
@cache
def integrateX(w,p,q,k):
    T={}
    for (a,n,i,j),t in pfX(p,q,k).items():
        if a==2:addY(T,hilbertN(w,-n),t,i,j)
        else:
            for z,r0 in gmon(w,a,n).items():addY(T,ONE,t*r0,i,j,h=z)
    return nz(T)
# Pairs of G words (x, y)
Z0={((),()):1}
def logprod(a,n):
    return {((a,)*i,(a,)*(n-i)):1 for i in range(n+1)}
A1=logprod(1,1);B1=logprod(0,1)
A2=logprod(1,2);B2=logprod(0,2)
# D0=2(Li2(x)-Li2(y))+log(xy)(log(1-x)-log(1-y))
D0={((0,1),()):-1,((1,0),()):1,((),(0,1)):1,((),(1,0)):-1,
    ((0,),(1,)):-1,((1,),(0,)):1}
wordpairs={'1':Z0,'a':A1,'d':B1,'aa':A2,'dd':B2,'f':D0}
# dD1/dx = (1/x-1/(1-x)-2/(x-y))D0 - log^2(A)/(2x)-log^2(B)/(2(1-x))
d1=((D0,1,-1,0,0),(D0,-1,0,-1,0),(D0,-2,0,0,1),
    (A2,-1,-1,0,0),(B2,-1,0,-1,0))
def mix(T,p,q,k,gg=()):
    V={}
    for (gx,gy),u in T.items():
        for g0,q0 in shuffle(gg,gx):
            addY(V,integrateX(g0,p,q,k),q0*u,g=gy)
    return nz(V)
@cache
def reflect(w):
    if not w:return ONE
    V=Counter()
    V[0,0,(),w]=1
    for (i,j,g,h),q in reflect(w[1:]).items():V[i,j,(1-w[0],)+g,h]+=q
    return nz(V)
@cache
def D1start():
    # K/J in the endpoint convention. [b^3]((1-y)^b-1+y^b K/J).
    V={}
    addY(V,ONE,g=(1,1,1))
    for k in (1,2,3):
        for (w,z),c in kseries(k).items():
            assert not z
            addY(V,{(0,0,w,()):c},g=(0,)*(3-k))
    return nz(V)
@cache
def kseries(n):
    if n==1:return {((1,),()):-1}
    return {((i,)+w,z):(-2 if i==0 else 1)*c for i in range(2)
            for (w,z),c in kseries(n-1).items()}
@cache
def D1end(side,n):
    if n==0:
        if not side:return D1start()
        T={}
        for (i,j,g,h),v in D1start().items():
            assert not i and not j
            addY(T,reflect(g),-v,h=h)
        return nz(T)
    # [delta^n] at log delta=0 from the derivative. Include all logarithms of dD1.
    T={}
    for P0,c,p,q,k in d1:
        assert not k or (k==1 and p==q==0)
        for (wx,wy),v in P0.items():
            for r0 in range(n+1):
                for m in range(len(wx)+1):
                    w0=limit(wx,side,r0,m)
                    if not w0:continue
                    u=n-1-r0
                    a=d=0
                    if k:
                        if u<0:continue
                        if side:d=-1-u;s=1
                        else:a=-1-u;s=-1
                    elif (p if not side else q)==-1:
                        if u!=-1:continue
                        s=1
                    else:
                        if u<0:continue
                        s=1
                    fac=F((1-2*side)*s*c*v*(-1)**m*factorial(m),n**(m+1))
                    for w,h in w0.items():addY(T,ONE,fac*h,a,d,wy,w)
    return nz(T)
@cache
def master1():
    # M=integral D1/(x-y), M'(y) from d_x+d_y, plus the two boundaries.
    V={}
    addY(V,mix(D0,-1,0,1))
    addY(V,mix(D0,0,-1,1),-1)
    addY(V,mix(D0,0,0,1),1,-1)
    addY(V,mix(D0,0,0,1),-1,0,-1)
    addY(V,mix(A2,-1,0,0),1,-1)
    addY(V,mix(B2,0,-1,0),-1,0,-1)
    addY(V,D1end(0,0),-1,-1)
    addY(V,D1end(1,0),-1,0,-1)
    M=Counter()
    for (i,j,w,z),q in nz(V).items():
        assert (i,j)in ((-1,0),(0,-1)),(i,j,w,z)
        M[0,0,(int(j!=0),)+w,z]+=q*(1 if i else -1)
    for (i,j,w,z),q in D1start().items():
        assert not i and not j and not z
        M[0,0,(),(0,)+w]-=q
    return nz(M)
@cache
def D1base(a,n):
    if a==2 and n==-1:return master1()
    T={};r=n+1
    if r:
        for side in (0,1):
            if a==2:
                addY(T,D1end(side,0),F(1,r)if side else F(-(-1)**abs(r),r),
                     r if not side else 0,r if side else 0)
            elif side==a and r<0:
                addY(T,D1end(side,-r),F((-1)**abs(r)if side else -1,r))
            elif side!=a:addY(T,D1end(side,0),F((2*side-1)*(side-a)**abs(r),r))
    for N0,c,p,q,k in d1:
        if r==0:addY(T,mix(N0,p,q,k,(a,)),-c)
        else:
            pp=p+(r if a==0 else 0);qq=q+(r if a==1 else 0);kk=k-(r if a==2 else 0)
            addY(T,mix(N0,pp,qq,kk),F(-c*((-1)**abs(r)if a==1 else 1),r))
    return nz(T)
@cache
def baseX(name,a,n):
    if name=='g':return D1base(a,n)
    return mix(wordpairs[name],n if a==0 else 0,n if a==1 else 0,-n if a==2 else 0)
@cache
def integrateY(i,j,w,z):
    S=Counter()
    for (a,n,_,_),c in pfX(i,j,0).items():
        for h,x0 in gmon(w,a,n).items():
            for u,v in shuffle(h,z):S[u]+=v*c*x0
    return nz(S)
def project(swap=False):
    V=defaultdict(Counter)
    for c,k,t,p,n,table in readtensor():
        for i,j,q in table:
            u=i+p[0];v=j+p[1];a=p[2];d=p[3]
            if swap:
                u,v=v,u;a,d=d,a;q*=(-1)**(n+int(t in ('f','g')))
            for (z,h,e,f),m in pfX(u,a,n).items():
                V[c,k,t,z,h][e+v,f+d]+=F(str(q))*m
    Yrows=defaultdict(dict)
    for (c,k,t,z,h),B in V.items():
        for (i,j),q in nz(B).items():
            addY(Yrows[c,k],baseX(t,z,h),q*((-1)**abs(h)if z==1 and t!='g'else 1),i,j)
    out={}
    for key,B in Yrows.items():
        U=Counter()
        for (i,j,w,z),q in nz(B).items():
            for u,v in integrateY(i,j,w,z).items():U[u]+=q*v
        out[key]=sp.expand(sum((sp.Rational(q.numerator,q.denominator)*endpoint(w)for w,q in nz(U).items()),sp.S.Zero))
    return simplify(out)
def main():
    T=project();U=project(True)
    print('forward',T,flush=True)
    delta=simplify({k:T.get(k,0)-U.get(k,0)for k in set(T)|set(U)})
    assert not delta,delta
    _,uv=tridata()
    assert {c:v for (c,j),v in T.items()if j==-1}==uv
    for c,v in uv.items():T[c,1]=sp.expand(T[c,1]+v*reg(common)[2])
    writeout({0:T},'interior')
if __name__=='__main__':main()
