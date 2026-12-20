"""Exact Laurent integration of the balanced four-body Gauss system."""
from v20backm1rv_core import *
from v20vseries_uvint import mon
from v20vseries_uvred import reduce
from v20backuv_int import partial
from itertools import product
from fractions import Fraction
import sympy as s
from functools import cache

U=P([0,1])
Z=s.zeta(2);T=s.zeta(3);L=s.log(2)
BASIS=(1,Z,T,Z**2,L,L**2,L**3,L*Z,L**4,L**2*Z,L*T,s.polylog(4,s.Rational(1,2)))

@cache
def pf(t):
    num=P([1]);den=P([1])
    for r,n in zip((U,1-U,1+U),t):
        if n>=0:num*=r**n
        else:den*=r**(-n)
    return tuple((a,n,Q(q.numerator,q.denominator))for a,n,q in partial('L',num,den))

def canonical(D):
    out={}
    for (col,system,(i,j),key,g),w in D.items():
        for a,n,h in pf(key):
            put(out,(col,system,2*i+j,a,n,g),w*h)
    return {key:x for key,x in out.items()if x}

def matrix(rates):
    A,B,C=rates
    return (((0,-A*C),(0,-A-B)),((0,0),(-1,B+C)))

@cache
def connection(system):
    va,ta,d=system
    mats=[]
    for p in (0,1):
        V=matrix(va)[p];T=matrix((*ta,0))[1-p]
        mats.append(s.Matrix(4,4,lambda i,j:
            V[i//2][j//2]*(int(i%2==j%2))+T[i%2][j%2]*int(i//2==j//2)
            +d*int(p==0 and i==j)))
    return tuple(mats)

def grat(*v):
    return tuple(sum(q**n for q in v[:2])-v[2]**n for n in range(2,7))

@cache
def branches(system,side):
    (A,B,C),(D,E),d=system
    if not side:
        V=grat(A,B,A+B)
        return ((d,combine(V,grat(D,E,D+E)),(1,s.Rational(1,E),0,0)),
                (d+E,combine(V,grat(E,-E,0)),(0,s.Rational(-1,E),0,0)))
    T=grat(D,E,D+E)
    return ((0,combine(T,grat(A,B+C,A+B+C)),(1,0,s.Rational(1,B+C),0)),
            (B+C,combine(T,grat(B,-B-C,-C)),(0,0,s.Rational(-1,B+C),0)))

@cache
def frob(system,side,i,n,k):
    # Strip the gamma factor and t^(lambda b) at either boundary.
    M=connection(system)
    r,g,y=branches(system,side)[i]
    if not n:
        Y=s.Matrix(y)
        assert M[side]*Y==r*Y
        return s.zeros(4,1)if k else Y
    if not k:return s.zeros(4,1)
    a=frob(system,side,i,n,k-1)
    c=sum((frob(system,side,i,m,k-1)for m in range(n)),s.zeros(4,1))
    return ((M[side]-r*s.eye(4))*a-M[1-side]*c)/n

@cache
def projected(system,word,br):
    if not word:return s.Matrix(branches(system,0)[br][2])
    return connection(system)[word[0]]*projected(system,word[1:],br)

@cache
def constant(a,n,w):
    v={tuple(1-i for i in g[::-1]):(-1)**len(g)*c for g,c in mon(w,a,n).items()}
    r=reduce(v)
    return sum((s.Rational(q)*BASIS[i]for i,q in r.items()),s.S.Zero)

@cache
def integrated(system,i,a,n,k):
    # At most k=3 in the direct bubble check (poles through b^-3).
    v=s.S.Zero
    if k>=0:
        for ell in range(k+1):
            for w in product((0,1),repeat=ell):
                x=constant(a,n,w)
                if not x:continue
                for j,(_,g,t)in enumerate(branches(system,0)):
                    v+=reg(g)[k-ell]*projected(system,w,j)[i]*x
    if a in (0,1)and n<0:
        for j,(r,g,t)in enumerate(branches(system,a)):
            if not r:continue
            for m in range(k+2):
                v+=s.Rational((-1)**(a*n),r)*reg(g)[k+1-m]*frob(system,a,j,-1-n,m)[i]
    return s.expand(v)

def value(D,hi):
    out=defaultdict(lambda:s.S.Zero)
    zero=defaultdict(lambda:s.S.Zero)
    for (col,system,i,a,n,g),w in D.items():
        if w.val()>hi+1:continue
        for p,r in w.series(hi+1).items():
            for j in range(hi+2-p):
                q=r*reg(g)[j]
                if not q:continue
                for k in range(-1,hi+1-p-j):
                    out[col,p+j+k]+=q*integrated(system,i,a,n,k)
                    if a==1 and n<0:
                        rate,gb,_=branches(system,a)[0]
                        # Ordinary logarithmic residue (the formal exponent 0).
                        for d in range(k+2):
                            zero[col,p+j+k]+=q*reg(gb)[k+1-d]*frob(system,1,0,-1-n,d)[i]*(-1)**abs(n)
    zero={k:s.expand(v)for k,v in zero.items()if s.expand(v)}
    assert not zero,zero
    return {k:s.expand(v)for k,v in sorted(out.items())if s.expand(v)}
