"""Gamma jets through b^5 and third order relative to a rapidity pole."""
from flint import fmpq as Q,fmpq_poly as P
from functools import cache
from math import comb,factorial
from collections import defaultdict
import sympy as sy

b=P([0,1]);one=P([1]);zero=P([])
def cut(v):return v.truncate(6)
def val(t,k):return t.get(k,zero)

def times(*args):
    r={0:one}
    for v in args:
        T=defaultdict(P)
        for i,p in r.items():
            for j,q in v.items():
                if -3<=i+j<=3:T[i+j]+=cut(p*q)
        r={i:q for i,q in T.items()if q}
    return r

def setpoint(x,y,z):
    global zeta
    zeta=(Q(0),Q(0),Q(x),Q(y),Q(2*x*x,5),Q(z))
    for f in (basic,gam,partial):f.cache_clear()

points=((0,0,0),(1,0,0),(-1,0,0),(0,1,0),(1,1,0),(0,0,1))
def value(t):
    q,x,y,u,w,z=map(lambda r:sy.Rational(str(r)),t)
    return sy.expand(q+(x-y)*sy.zeta(2)/2+((x+y)/2-q)*sy.zeta(2)**2+
                     (u-q)*sy.zeta(3)+(w-u-x+q)*sy.zeta(2)*sy.zeta(3)+(z-q)*sy.zeta(5))

@cache
def harmonic(n,j):return sum((Q(1,m**j)for m in range(1,n+1)),Q(0))
@cache
def basic(n,s):
    # n<=0: coefficient of 1/(s*b), otherwise regular leading constant.
    if n<=0:fac=Q((-1)**(-n),factorial(-n));width=-n
    else:fac=Q(factorial(n-1));width=n-1
    L=[zero for _ in range(4)]
    for j in range(1,6):
        c=((-1)**j*zeta[j]+(1 if n<=0 else (-1)**(j-1))*harmonic(width,j))/j
        for k in range(min(3,j)+1):L[k][j]=c*comb(j,k)*s**(j-k)
    if n<=0 and s:
        fac/=s
        for k in range(1,4):L[k][0]=Q((-1)**k,k)/s**k
    return fac,tuple(L)

@cache
def partial(n,s,t):
    c,L=basic(n,s)
    if n<=0 and not s:
        assert t
        c/=t
    return c,tuple(q*t**k for k,q in enumerate(L))
@cache
def gam(m,N,D):
    # b^m times a balanced ratio with e^(gamma*x) stripped at each Gamma shift.
    fac=Q(1);L=[P([])for _ in range(4)];idx=0
    for sign,A in ((1,N),(-1,D)):
        for n,s,t in A:
            if n<=0:
                m-=sign
                if not s:
                    if not t:
                        if sign<0:return {}
                        raise ZeroDivisionError((n,s,t))
                    idx-=sign
            c,l=partial(n,s,t)
            fac=fac*c if sign==1 else fac/c
            for j,v in enumerate(l):L[j]+=sign*v
    assert m>=0,(m,N,D)
    if m>5:return {}
    S=[fac]
    for k in range(1,6-m):S.append(sum(j*L[0][j]*S[k-j]for j in range(1,k+1))/k)
    f=[P([0]*m+S)]
    for k in range(1,4):
        f.append(cut(sum((L[j]*f[k-j]*j for j in range(1,k+1)),P([]))/k))
    return {idx+j:v for j,v in enumerate(f)if v and idx+j<=3}
