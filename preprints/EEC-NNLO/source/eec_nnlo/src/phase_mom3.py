"""Exact two-detector transform on labelled massless phase-space polynomials.
Q=1. Normalization dPhi_n / Phi_2 * (16 pi^2)^(n-2). No color, couplings or
symmetry factors. A single unordered pair includes both orders.
"""
from flint import fmpq as F,fmpq_mpoly_ctx
from itertools import combinations
from functools import lru_cache
from math import comb,factorial
from pathlib import Path
from mpmath import mp
import json
ROOT=Path(__file__).resolve().parents[1]
@lru_cache(None)
def ctx(n):
    return fmpq_mpoly_ctx.get(tuple("s%d%d"%(i+1,j+1) for i,j in combinations(range(n),2)))
def sij(n):
    return dict(zip(combinations(range(n),2),ctx(n).gens()))
def rat(x):return mp.mpf(int(x.p))/int(x.q)
def beta(x,y):return F(factorial(x-1)*factorial(y-1),factorial(x+y-1))
out=fmpq_mpoly_ctx.get(('g','a','b','m'))
mid=fmpq_mpoly_ctx.get(('g','a','b','m','t','x','y'))
large=fmpq_mpoly_ctx.get(('g','a','b','m','t','x','y','d1','d2','d3'))
G,A,B,M,T,X,Y=mid.gens()
base=(A-X,B-Y,T)
Gram=[[base[i]*base[j] for j in range(3)] for i in range(3)]
for (i,j),v in zip(combinations(range(3),2),(G,X,Y)):
    Gram[i][j]=Gram[j][i]=base[i]*base[j]-2*(M-T)*v

@lru_cache(maxsize=1024)
def omega(h):
    # Wick reduction for a unit direction on S^2.
    n=sum(h)
    if n==0:return mid.constant(1)
    if n%2:return mid.constant(0)
    i=next(i for i in range(3) if h[i])
    a=list(h);a[i]-=1
    v=mid.constant(0)
    for j in range(3):
        if a[j]:
            b=a.copy();b[j]-=1
            v+=Gram[i][j]*a[j]*omega(tuple(b))
    return v*F(1,n+1)

@lru_cache(None)
def beam(x,y):
    # average [s_ip/(w A)]^x [s_jp/(w B)]^y, ascending in Z
    return tuple(F((-1)**k*comb(x,k)*comb(y,k),(1+x+y)*comb(x+y,k)) for k in range(min(x,y)+1))

def stage(q):
    # Stream the ten-index tensor in modest chunks to avoid a large Python tuple copy.
    t=mid.constant(0)
    for start in range(0,len(q),80000):
        pieces={}
        for i in range(start,min(start+80000,len(q))):
            e=q.monomial(i)
            if sum(e[7:])%2:continue
            pieces.setdefault(e[7:],{})[e[:7]]=q.coefficient(i)
        for h,v in pieces.items():
            t+=mid.from_dict(v)*omega(h)
    return t

def split(P,n,i,j,spectator=None,stage_fn=stage):
    # i,j measured. For n=5, p is the first recoil, q,r its two siblings.
    g,a,b,m,t,x,y,d,e,f=large.gens()
    rest=[k for k in range(n) if k!=i and k!=j]
    if spectator is not None:
        rest.remove(spectator);rest.insert(0,spectator)
    idx=[i,j]+rest
    def edge(k,l):return tuple(sorted([idx[k],idx[l]]))
    dic={edge(0,1):g}
    if n==3:
        dic.update({edge(0,2):a,edge(1,2):b})
    else:
        if n==4:
            x=large.constant(0);y=x;t=x
        else:
            dic.update({edge(0,2):x,edge(1,2):y,edge(2,3):(t+f)/2,edge(2,4):(t-f)/2})
        for l,sign in ((n-2,1),(n-1,-1)):
            dic[edge(0,l)]=(a-x+sign*d)/2
            dic[edge(1,l)]=(b-y+sign*e)/2
        dic[edge(n-2,n-1)]=m-t
    # Form entries in a common context; flint substitution is over QQ.
    u=P.compose(*(dic[k] for k in combinations(range(n),2)))
    return stage_fn(u)
def reduce_pair(P,n,i,j,spectator=None):
    if n not in (3,4,5):raise ValueError('only n=3,4,5')
    r=split(P,n,i,j,spectator)
    if n<5:return out.from_dict({key[:4]:v for key,v in r.to_dict().items() if not any(key[4:])})
    # recoil mass normalization m/2 times radial law 2w dw
    v={}
    for (g,a,b,m,t,x,y),c in r.to_dict().items():
        q=c*F(1,2+t+x+y)
        for k,w in enumerate(beam(x,y)):
            key=g+k,a+x-k,b+y-k,m+1+t+k
            v[key]=v.get(key,0)+q*w
    return out.from_dict(v)

def transform(poly,n):
    # expansion terms (z^e * 2F1(l,l;r;z)).  No numerical quadrature.
    weights={}
    for (g,a,b,m),c in poly.to_dict().items():
        if n==3 and m:continue
        if a>b:a,b=b,a
        l=3+g+a
        for k in range(a+1 if n!=3 else 1):
            h=3+(n>3)+g+b+m+k
            w=c*comb(a,k)*beta(l,h)/2
            if n!=3:w*=beta(3+g+b,1+m+k)
            for t in range(a-k+1):
                key=tuple(map(int,(g+k+t,l,l+h)))
                weights[key]=weights.get(key,0)+w*comb(a-k,t)*(-1)**t
    return {k:v for k,v in weights.items() if v}
@lru_cache(maxsize=4500)
def hypergeom(l,r,z,dps):
    """2F1(l,l;r;z) reduced by u=1-z t for positive integer Euler indices."""
    h=r-l
    if min(l,h)<1:raise ValueError("positive Euler indices required")
    if z<mp.mpf('.7'):return mp.hyp2f1(l,l,r,z)
    with mp.workdps(dps+int(r*(2-mp.log10(z)))+10):
        a=1-z
        vals={j:((1-a**j)/j if j else -mp.log(a)) for j in range(1-l,h)}
        T=mp.fsum((-1)**i*comb(l-1,i)*comb(h-1,j)*(-a)**(h-1-j)*vals[i+j+1-l]
                  for i in range(l) for j in range(h))
        return T*z**(1-r)/rat(beta(l,h))
def evaluate(rows,z):
    z=mp.mpf(z)
    if not 0<z<1:raise ValueError('0<z<1')
    f={}
    for (e,l,r),v in rows.items():
        f[l,r]=f.get((l,r),0)+z**e*rat(v)
    return mp.fsum(c*hypergeom(int(l),int(r),z,mp.dps) for (l,r),c in f.items())
def dump(rows):
    return [[*map(int,key),int(v.p),int(v.q)] for key,v in sorted(rows.items())]
def read(tab):
    return {tuple(k[:3]):F(*k[3:]) for k in tab}
def value(P,n,i,j,z):
    return evaluate(transform(reduce_pair(P,n,i,j),n),z)
if __name__=='__main__':
    mp.dps=34
    for n in (3,4,5):
        x=sij(n)
        for P in (ctx(n).constant(1),sum(x.values()),x[0,2],x[0,2]*x[1,n-1]):
            q=reduce_pair(P,n,0,1)
            print(n,str(P)[:25],q,evaluate(transform(q,n),'.5'))
