"""X face, U=M beta_0 beta_2.  Six-letter canonical scalar triangle.

The returned vector is (1,K) at p0=0 and (1,B1,B2) at p0>0.
No outer rational coefficient, Gamma(1-b), M^(b-1), or rapidity factors
are included by vector() or triangle(). See derivations/v20backr1single_x.md.
"""
from itertools import permutations
from functools import lru_cache
from mpmath import mp

# u,Y,t,h,C,D in the order of v20backm1rv_face.S
S={1:None,3:(1,0,0,0,0,0),5:(0,1,0,1,0,0),9:(0,1,1,0,0,0),
   7:(0,0,0,0,0,1),11:(0,0,0,0,1,0),13:(0,1,0,0,0,0),
   15:(0,0,0,0,0,0),6:(1,0,1,0,0,0),10:(1,0,0,1,0,0),12:(0,1,0,0,0,0)}
def chains():
    for i,j,k in permutations((2,4,8)):
        yield 1,1+i,1+i+j
        yield 1+k,1+k+i,15

def add(*args):return tuple(map(sum,zip(*args)))
def sub(x,y):return tuple(i-j for i,j in zip(x,y))
def factors(Y,t):return 1-Y,Y,t,1-t,1-Y*(1-t),1-Y*t
def p(mask,Y,t):
    return sum(f for i,f in zip((2,4,8),(1-Y,Y*(1-t),Y*t))if mask&i)
def abc(G,Y,t):
    x,y,z=G
    return p(x,Y,t),p(y^x,Y,t),p(z^y,Y,t)

@lru_cache(None)
def system(G):
    """Return six residues dV=b sum_i A_i V dlog f_i, before scalar weights."""
    assert G in set(chains())
    x,y,z=G
    a=S[(x^y)|1];c=S[(y^z)|1]
    n=2 if x==1 else 3
    A=[[[0]*n for _ in range(n)]for _ in range(6)]
    def put(row,col,vec,k=1):
        for m,v in zip(A,vec):m[row][col]+=k*v
    if x==1:
        put(1,0,sub(c,S[z]))
        put(1,1,sub(a,c))
    else:
        # R_i=dlog|s_i|, T_i=dlog(1+s_i), D=dlog(s_1-s_2)
        R=(sub(a,S[x]),c)
        T=(sub(S[y],S[x]),S[y])
        D=add(S[(x^z)|1],sub(S[y],S[x]))
        for i,j in [(0,1),(1,0)]:
            put(i+1,0,T[i])
            put(i+1,i+1,sub(add(T[i],T[j]),D))
            put(i+1,i+1,R[i],-1)
            put(i+1,j+1,sub(D,R[j]))
    return tuple(tuple(map(tuple,m))for m in A)

def weighted(G,chi):
    """Add (Y u^2 t h)^(chi*b) M^b to the connection."""
    a=system(tuple(G))
    shifts=add(S[G[0]^G[2]],(2*chi,chi,chi,chi,0,0))
    return tuple(tuple(tuple(v+(s if i==j else 0) for j,v in enumerate(row))
                       for i,row in enumerate(m))for s,m in zip(shifts,a))

def tangent(G,b):
    """Regularized double origin Y,t -> 0, with all power coefficients summed."""
    x,y,z=G
    i,j=x^y,y^z
    # u >> Y(1-t) >> Yt
    g=mp.gamma(1+b)*mp.gamma(1-b)
    f=mp.gamma(1+2*b)*mp.gamma(1-b)/mp.gamma(1+b)
    if x==1:return mp.matrix([1,g if j<i else 1])
    big=i<(x^1)
    return mp.matrix([1,(g if j==2 else 1)-f if big else 0,
                        (g if big else f)-1 if j==2 else 0])

def vector(G,b,Y,t):
    """Euler integral, for numerical checks at real 0<b<1."""
    d,a,c=abc(G,Y,t)
    if not d:
        return mp.matrix([1,mp.hyp2f1(1,b,1+b,-c/a)])
    A=a/d
    def f(r):return (r*r*(d+a)**2/((d+a*r)*(1-c*r)))**b
    spans=sorted({mp.mpf(0),mp.mpf(1),mp.mpf('.5'),1/(1+A),1-c})
    J=2*b*mp.quad(lambda r:f(r)/r,spans)
    B1=b*mp.quad(lambda r:f(r)*A/(1+A*r),spans)
    return mp.matrix([1,B1,J-1-B1])

def triangle(G,b,Y,t):
    d,a,c=abc(G,Y,t)
    v=vector(G,b,Y,t)
    return mp.beta(b,b)/(2*b*(d+a))*(2*v[1] if not d else sum(v))

