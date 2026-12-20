"""Analytic Gamma jets for local finite parts.
At a fixed zeta point, return b^r times the regular, linear and quadratic
coefficients of a product with argument n+b*(a+t*u). Euler constants cancel
in every complete term. u counts logarithm insertions divided by b.
"""
from v20rfguard import guard
if __name__=='__main__':guard(870)
from v20backr2_faces import *
from math import factorial,comb
from operator import mul
import sympy as sp
CAP=6
def cut(x):return x.truncate(CAP)
def jet3(x):return tuple(cut(v)for v in x)
zero0=P([])
UNIT=(one,zero0,zero0)
ZERO=(zero0,zero0,zero0)
def multiply(A,B):
    a,b1,c=A;x,y,z=B
    return cut(a*x),cut(a*y+b1*x),cut(a*z+b1*y+c*x)
def apply(A,x):return tuple(cut(y*x)for y in A)
def add(A,B):return tuple(x+y for x,y in zip(A,B))
@cache
def harm(n,j):return sum((Q(1,k**j)for k in range(1,n+1)),Q(0))
def weight(n):return Q(factorial(n-1))if n>=1 else Q((-1)**(-n),factorial(-n))
@cache
def regular(n,j):
    # j times the log coefficient after removal of a possible simple pole.
    return (-1)**j*ZETA[j]+((-1)**(j-1)*harm(n-1,j)if n>0 else harm(-n,j))
@cache
def psi(n,a,t=0):
    # b*(psi(n+a*b+t*b*u)+EulerGamma) up to linear order in u.
    assert n>0 or a
    x=[-Q(1,a)if n<=0 else Q(0)]
    y=[Q(t,a*a)if n<=0 else Q(0)]
    for j in range(1,CAP):
        v=regular(n,j)
        x.append(v*a**(j-1));y.append(v*(j-1)*a**(j-2)*t if j>=2 else Q(0))
    return P(x),P(y),zero0

@lru_cache(70000)
def product0(r,N,D):
    # Multiply regular logarithms, treating simple poles separately.
    q=Q(1);v=UNIT
    A=[Q(0)]*CAP;B=[Q(0)]*CAP;C=[Q(0)]*CAP
    for sign,W in ((1,N),(-1,D)):
        for u in W:
            n,a=u[:2];t=u[2]if len(u)>2 else 0
            q=q*weight(n)if sign==1 else q/weight(n)
            if n<=0:
                r-=sign
                if sign==1:
                    assert a,(u,N,D)
                    v=multiply(v,(P([Q(1,a)]),P([Q(-t,a*a)]),P([Q(t*t,a**3)])))
                else:
                    if not a and not t:return ZERO
                    v=multiply(v,(P([a]),P([t]),zero0))
            if not a and not t:continue
            for j in range(1,CAP):
                z=sign*regular(n,j)
                A[j]+=z*a**j
                if t:
                    B[j]+=z*a**(j-1)*t
                    if j>=2:C[j]+=z*a**(j-2)*Q((j-1)*t*t,2)
    assert r>=0,(r,N,D)
    if r>=CAP:return ZERO
    z=[q]
    for j in range(1,CAP-r):z.append(sum((z[j-l]*A[l]for l in range(1,j+1)),Q(0))/j)
    x=P([0]*r+z)
    w=P(B)
    return apply(multiply(v,(one,w,P(C)+w*w/2)),x)
def prodjet(r,N,D=()):return product0(r,tuple(tuple(map(int,t))for t in N),tuple(tuple(map(int,t))for t in D))

@cache
def transverse(i,j,x=0,y=0):
    # b times the integral of X^(i+x*b*u) Y^(j+y*b*u).
    N=((1+i,1,x),(1+j,1,y),(-1-i-j,-1,-x-y))
    D=((-i,0,-x),(-j,0,-y),(2+i+j,2,x+y))
    return prodjet(1,N,D)
@cache
def norm():
    return prodjet(0,[(1,-1),(1,1)],[(2,1),(1,-2),(1,2)])[0]/2

@cache
def radial(d,s,e,t):
    # b FP_phi B(d+s*b+phi,e+t*b-b*u-phi).
    if s or d>0:
        return prodjet(1,[(d,s),(e,t,-1)],[(d+e,s+t,-1)])
    assert t>0
    w=prodjet(0,[(e,t,-1)],[(d+e,t,-1)])
    g,h,z=psi(e,t,-1)
    return apply(multiply(w,(b*harm(-d,1)-g,-h,z)),weight(d))

@cache
def powers0(sh,L):
    l,h,total,J,W=sh
    N=[(L,-1),(l-L,1),(h-L,1)]
    D=[(l,0),(h,0),(total-2*L,2)]
    def pref(*ints):
        return prodjet(2,N+[(i,1)for i in ints],D+[(i+1,1)for i in ints])[0]
    if J==(0,0):return ((-L,1,0,0,pref()),)
    if W==(0,0):return ((0,0,0,0,pref()),)
    if J==W==(1,0):return ((0,0,-L,1,pref()),)
    T=defaultdict(pp)
    def add0(m,rec,q,*ints):
        for i in range(m+1):
            f=1+i-L
            v=q*((-1)**(m-i)*comb(m,i))*pref(*ints,f)
            d=-m-1 if rec else m-i
            T[d,0,f,1]+=v
            T[d+(0 if rec else f),0 if rec else 1,0,0]-=v
    if J==(1,0):
        for m,q in mon(W):add0(m,1,q)
    elif W==(1,0):
        for m,q in mon(J):add0(m,0,q)
    else:
        for m,q in mon(J):
            for n,t in mon(W):
                add0(m,0,q*t,m+n+2-L);add0(n,1,q*t,m+n+2-L)
    return tuple((*k,v)for k,v in T.items()if v)

@cache
def external(sh,L,R,U):
    T=ZERO
    for i,s,j,t,q in powers0(sh,L):
        d=R+i;e=-U-j-d
        T=add(T,apply(radial(d,s,e,3-t-s),q))
    return T
def loop0(sh,L):
    v=powers0(sh,L)
    assert len(v)==1 and v[0][:4]==(0,0,0,0)
    return v[0][-1]
def setz(u,v,w):
    global ZETA
    ZETA=(Q(0),Q(0),Q(u),Q(v),Q(2*u*u,5),Q(w))
    for f in (regular,psi,product0,norm,transverse,radial,powers0,external):f.cache_clear()

POINTS=[(0,0,0),(1,0,0),(-1,0,0),(0,1,0),(0,0,1),(1,1,0)]
def restore(val):
    a,p,m,q,t,w=map(lambda s:sp.Rational(str(s)),val)
    return sp.expand(a+(p-m)*sp.zeta(2)/2+(p+m-2*a)*sp.zeta(2)**2/2
       +(q-a)*sp.zeta(3)+(t-a)*sp.zeta(5)+(w-p-q+a)*sp.zeta(2)*sp.zeta(3))

def reconstruct(func,name):
    rows=[]
    for point in POINTS:
        setz(*point)
        rows.append(func())
    keys=sorted(set().union(*rows))
    res=[]
    for col,k,*aux in keys:
        for j in range(CAP):
            x=restore([T.get((col,k,*aux),zero0)[j]for T in rows])
            if x:res.append([colors[col],1-k,*aux,j-5,str(x)])
    (results/f'v20backr2_{name}.json').write_text(json.dumps(res,indent=1)+'\n',encoding='utf8')
    return res

def edges():
    # The two adjacent charts have identical x=0 or y=0 edge terms.
    T=defaultdict(pp)
    for u in (0,2):
        for k in (1,2):
            for (col,sh,L,X,Y,R,U,A,C,s),p in readface(u,k):
                assert not(A or C or s)
                z=external(sh,L,R,U)
                v=transverse(X,Y,int(u==2),int(u==0))
                q=multiply(z,v)
                # [u^1] gives log(Q X_soft) times b, with the additional
                # coefficients from the Q^lambda Taylor source.
                T[col,k]-=cut((q[1]*p[0]+q[0]*p[1]*b)*norm())
    return T
if __name__=='__main__':print(reconstruct(edges,'edge'))
