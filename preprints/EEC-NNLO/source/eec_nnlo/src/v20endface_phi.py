"""One-dimensional products of Gauss functions and adjacent-index reduction.
The first Gauss function has argument z, the second has argument 1-z.
"""
from collections import defaultdict
from functools import lru_cache
from itertools import product
from math import comb
import sympy as s
from moments_ggg_weight import integrate
from moments_v0 import at_one
from v20end_barnes import e,truncate
from v20endface_ss import partial

# Each term t[k,i,j,a] is an exact rational coefficient of
# e^k z^i (1-z)^j times basis component a.
cap=11
def add(*xs):
    a=defaultdict(int)
    for x in xs:
        for k,v in x.items():a[k]+=v
    return {k:v for k,v in a.items() if v}

@lru_cache(None)
def power(i,j):
    return tuple((0 if b else -n,-n if b else 0,m*((-1)**abs(n) if b else 1))
                 for (b,n),m in partial(i,j).items())

def canonical(x):
    a=defaultdict(int)
    for (l,i,j,k),v in x.items():
        for r,q,m in power(i,j):a[l,r,q,k]+=m*v
    return {k:v for k,v in a.items() if v}

@lru_cache(None)
def ratio(c):
    return truncate(c,cap)

def sc(x,c=1,z=0,w=0):
    if c==0:return {}
    out=defaultdict(int)
    for n,d in ratio(c).items():
        for (l,i,j,a),v in x.items():
            if l+n<=cap:out[n+l,i+z,j+w,a]+=d*v
    return {k:v for k,v in out.items() if v}

def shift_gauss(a,b,c,di,dj,dk,U,V,return_pair=False):
    """U=F(a,b;c;z), V=z F'(a,b;c;z). Integer shifts."""
    for flip,d in [(False,di),(True,dj)]:
        if flip:a,b=b,a
        while d>0:
            F=add(U,sc(V,1/a))
            D=add(sc(U,b,1,-1),V,sc(V,(a+b)/a,1,-1),sc(V,(1-c)/a,0,-1))
            U,V=F,D
            d-=1
            a+=1
        while d<0:
            F=add(U,sc(U,b/(a-c),1),sc(V,-1/(a-c),0,1))
            U,V=F,add(sc(U,a-1),sc(F,1-a))
            a-=1
            d+=1
        if flip:a,b=b,a
    while dk<0:
        F=add(U,sc(V,1/(c-1)))
        D=add(sc(U,a*b/(c-1),1,-1),sc(V,(a+b-c+1)/(c-1),1,-1))
        U,V=F,D
        c-=1
        dk+=1
    while dk>0:
        h=c/((c-a)*(c-b))
        F=add(sc(U,(c-a-b)*h),sc(V,h,-1,1))
        U,V=F,add(sc(U,c),sc(F,-c))
        c+=1
        dk-=1
    if return_pair:return canonical(U),canonical(V)
    return canonical(U)

def params(scheme):
    # a_A,c_A,a_E,b_E,c_E,r_z,r_w.
    if scheme=='PP':return -3,-2,-3,-6,-11,-2,-4
    if scheme=='SS':return 0,1,-6,-6,-8,-5,-1
    raise KeyError(scheme)

@lru_cache(None)
def angular(scheme,i,j,k):
    a,c,_,_,_,_,_=params(scheme)
    F={(0,0,0,0):1}
    if j<=0 or (a==0 and i<=0):
        n=min((-j if j<=0 else 100),(-i if a==0 and i<=0 else 100))
        return add(*(sc(F,s.rf(a*e+i,l)*s.rf(j,l)/(s.rf(c*e+k,l)*s.factorial(l)),z=l)
                     for l in range(n+1)))
    U={(0,0,-1,1):1}
    V=add(sc(U,1+a*e,1,-1),sc(U,-c*e,0,-1),sc(F,c*e,0,-1))
    return shift_gauss(1+a*e,s.Integer(1),1+c*e,i-1,j-1,k-1,U,V)

@lru_cache(None)
def energy(scheme,i,j,k):
    _,_,a,b,c,_,_=params(scheme)
    vals=shift_gauss(a*e,b*e,1+c*e,i,j,k-1,{(0,0,0,0):1},{(1,0,0,1):1})
    return {(l,r,q,v):n for (l,q,r,v),n in vals.items()}

def tensor(a,b):
    out=defaultdict(int)
    for (m,i,j,k),v in a.items():
        for (n,q,r,l),u in b.items():
            if m+n<=cap:out[m+n,i+q,j+r,2*k+l]+=u*v
    return canonical(out)

@lru_cache(None)
def matrices(scheme):
    a,c,A,B,C,p,q=params(scheme)
    x=s.Matrix([[0,0],[c,-c]])
    y=s.Matrix([[0,0],[0,c-a]])
    u=s.Matrix([[0,0],[-A*B,C-A-B]])
    v=s.Matrix([[0,1],[0,-C]])
    return tuple(s.kronecker_product(t,s.eye(2))+s.kronecker_product(s.eye(2),w)+k*s.eye(4)
                 for t,w,k in [(x,u,p),(y,v,q)]),(v,u)

@lru_cache(None)
def base(scheme,k):
    mat=matrices(scheme)[1]
    b=s.zeros(2,1)
    for word in product((0,1),repeat=k):
        u=s.Matrix([1,0])
        for i in reversed(word):u=mat[i]*u
        if u[0] or u[1]:b+=u*at_one(word)
    return s.Matrix([*b,*b])

@lru_cache(None)
def words(scheme,k):
    # Tangential value at z=0 and iterated transport.
    if k<0:return {}
    out={():base(scheme,k)}
    if k>0:
        for w,f in words(scheme,k-1).items():
            for a,m in enumerate(matrices(scheme)[0]):out[(a,)+w]=m*f
    return out

@lru_cache(None)
def moment(scheme,p,q,k):
    total=s.zeros(4,1)
    for a,f in words(scheme,k).items():
        value=sum(m*integrate(b,n,a) for (b,n),m in partial(p,q).items())
        total+=value*f
    return total.applyfunc(s.expand)

