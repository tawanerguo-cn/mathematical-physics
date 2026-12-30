"""Energy and a common spectator azimuth for the rational five-body trees.
Use the quadratic-field residue and the primitive routines of v20sing_rr*.
"""
from v20mixp import F,ROOT,grouped,norm,mpair,Counter,defaultdict,lru_cache,combinations
from v20sing_rrresidue import ring,w,r,T,one,decompose,compact
from math import prod
import json,time
def shape(z=F(1,2),det=(0,4),p=(1,1,1),K=5,b=((1,0),(1,1),(-2,-1))):
    """First row p_k>0, second K p_k+exp(i theta) b_k, only unobserved columns."""
    p=list(map(F,p));K=F(K);z=F(z);b=list(map(mpair,b))
    assert all(sum(u*v[j]for u,v in zip(p,b))==0 for j in [0,1])
    assert all(x>0 for x in p) and K>0 and 0<z<1
    U=sum(x*x for x in p)
    B=sum(norm(x)for x in b)
    V=K*K*U+B
    assert B/V<z
    a=(z-B/V)/(1-z)
    M=1+a;D=z*M
    F0=(1+r)*(1+M*r)
    i,j=det
    rest=[k for k in range(5) if k not in det]
    u=[e**2/U for e in p]
    v=[((K*K*e*e+norm(t))*T+2*K*e*(t[0]*(1-w*w)-2*t[1]*w))/V for e,t in zip(p,b)]
    assert sum(u)==1 and sum(v)==T
    mass={(1<<i)+(1<<j):a*a*r*T}
    for s,h in enumerate(rest):
        mass[(1<<i)+(1<<h)]=a*(1+r)*v[s]
        mass[(1<<j)+(1<<h)]=a*r*(1+M*r)*u[s]*T
    for (s,h),(t,l) in combinations(enumerate(rest),2):
        d=norm(tuple(p[s]*b[t][j]-p[t]*b[s][j]for j in (0,1)))/(U*V)
        mass[(1<<h)+(1<<l)]=d*F0*T

    for m in range(32):
        if m.bit_count()>=3:mass[m]=sum(P for k,P in mass.items()if k.bit_count()==2 and k&m==k)
    assert mass[31]==D*F0*T
    f=a**5*r**2*T/(2*z**2*(1-z)*D**3)
    return dict(s=mass,f=f,g=F0,z=z,U=U,V=V,p=p,b=b,K=K,det=det,D=D,M=M)
def rational_orbit(tab,sh):
    """One numerator/denominator per colour in Q[w,r]."""
    masses=sh['s']
    @lru_cache(None)
    def mon(ex):
        return prod((masses[k]**m for k,m in enumerate(ex)if m),start=one)
    den=Counter()
    for _,E in tab:den|=Counter(E)
    def mul(d):return prod((masses[k]**m for k,m in d.items()if m),start=one)
    common=mul(den)
    D=sh['g']*common
    col=defaultdict(lambda:ring.constant(0))
    @lru_cache(12)
    def rest(E):return common//mul(Counter(E))
    for (c,E),raw in tab.items():
        N=sum(v*mon(ex) for ex,v in raw.items())
        col[c]+=N*rest(E)
    out={}
    for c,v in col.items():
        f=v*sh['f']
        common=f.gcd(D)
        out[c]=f//common,D//common
    return out
def single_valued(N,D):
    vals,info=decompose(N,D)
    return [compact(t) for t in vals],info
