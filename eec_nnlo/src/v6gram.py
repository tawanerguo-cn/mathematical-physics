"""Casimir operator on bare five-body q Q Qbar qbar g blocks. No expansion of propagators."""
from flint import fmpq as F
from itertools import combinations
from functools import lru_cache
from math import prod
from pathlib import Path
import cdrq5 as q,json,sys
out=Path(__file__).resolve().parents[1]/'results/v6gram.json'
# Jet slots are value, vector of first derivatives, contracted second derivative.
class Jet:
    def __init__(u,x,d,l):
        u.x=F(x);u.d=d;u.l=F(l)
    def __add__(u,v):
        if not isinstance(v,Jet):return Jet(u.x+v,u.d,u.l)
        return Jet(u.x+v.x,tuple(a+b for a,b in zip(u.d,v.d)),u.l+v.l)
    __radd__=__add__
    def __mul__(u,v):
        if not isinstance(v,Jet):return Jet(u.x*v,tuple(a*v for a in u.d),u.l*v)
        return Jet(u.x*v.x,tuple(a*v.x+b*u.x for a,b in zip(u.d,v.d)),u.l*v.x+v.l*u.x+2*gamma(u.d,v.d))
    __rmul__=__mul__
    def __pow__(u,r):
        if not r:return Jet(1,(F(0),)*len(u.d),0)
        return Jet(u.x**r,tuple(a*r*u.x**(r-1) for a in u.d),
           r*u.x**(r-1)*u.l+r*(r-1)*u.x**(r-2)*gamma(u.d,u.d))
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def geom(m,method):
    global gamma
    # 5 rays, unit energy. No two are parallel or antiparallel.
    P=[(6,8,0),(6,-8,0),(-4,0,0),(-4,0,3),(-4,0,-3)]
    P=[tuple(F(a,34) for a in p+(0,)*(m-3)) for p in P]
    E=[F(x,34) for x in (10,10,4,5,5)]
    pairs=q.PAIRS+[(i,i) for i in range(5)]
    def Q(i,j):return dot(P[i],P[j])
    if method=='gram':
        M=[[2*(Q(i,k)*Q(j,l)+Q(i,l)*Q(j,k))-4*Q(i,j)*Q(k,l)/m for k,l in pairs] for i,j in pairs]
        def gamma(a,b):return sum(x*sum(y*z for y,z in zip(r,b) if z) for x,r in zip(a,M) if x)
        gram=[Jet(Q(i,j),tuple(F(int((i,j)==p)) for p in pairs),Q(i,j)*(2*m+2-F(4,m))) for i,j in pairs]
    else:
        gens=[]
        for k in range(1,m):
            gens.append(([tuple(u*(int(i<k)-k*(i==k)) for i,u in enumerate(p)) for p in P],F(1,k*(k+1))))
        for a,b in combinations(range(m),2):
            gens.append(([tuple(p[b] if i==a else p[a] if i==b else F(0) for i in range(m)) for p in P],F(1,2)))
        def gamma(a,b):return sum(w*x*y for x,y,(_,w) in zip(a,b,gens))
        gram=[Jet(Q(i,j),tuple(2*dot(v[i],P[j]) for v,_ in gens),sum(4*w*dot(v[i],v[j]) for v,w in gens)) for i,j in pairs]
    ej=[Jet(e,tuple(b/(2*e) for b in v.d),v.l/(2*e)-gamma(v.d,v.d)/(4*e**3)) for e,v in zip(E,gram[10:])]
    s=[2*(ej[i]*ej[j]+(-1)*u) for (i,j),u in zip(q.PAIRS,gram)]
    # cos(theta) identity, all ten tagged pairs
    for (i,j),u in zip(q.PAIRS,gram):
        c=u*(ej[i]**-1)*(ej[j]**-1)
        assert c.l==-2*c.x*(1-c.x**2)
        assert gamma(c.d,c.d)==2*(1-c.x**2)**2
    # Relative changes of the elementary masses and the energies
    variables=s+ej
    L=[v.l for v in variables]
    M=[[gamma(i.d,j.d) for j in variables] for i in variables]
    return [v.x for v in variables],L,M
def apply(m,terms):
    V,L,M=geom(m,'gram')
    # Check independent basis by explicit trace-free shears, no tensor projector.
    assert (V,L,M)==geom(m,'directions')
    # Each factor is a sum of elementary s_ij or E_i.
    @lru_cache(None)
    def jet(k):
        if k==-1:return tuple(range(10,15))
        if k<=-2:return (-k-2,)
        return tuple(j for j,(a,b) in enumerate(q.PAIRS) if k>>a&1 and k>>b&1)
    @lru_cache(None)
    def val(k):return sum(V[i] for i in jet(k))
    @lru_cache(None)
    def lap(k):return sum(L[i] for i in jet(k))/val(k)
    @lru_cache(None)
    def bil(k,l):return sum(M[i][j] for i in jet(k) for j in jet(l))/val(k)/val(l)
    @lru_cache(None)
    def weight(d,ex):
        # Degree P - number of denominator factors = -2, with E_i E_j the degree is -2 in p.
        assert sum(ex)-len(d)==-2
        h={-1:-(4*m-5)+2}
        for mask in d:h[mask]=h.get(mask,0)-1
        for j,e in enumerate(ex):
            if e:h[-2-j]=int(e)
        # First lift without any of the five inverse energies.
        v=prod(val(k)**b for k,b in h.items())
        b=sum(u*(lap(k)-bil(k,k)) for k,u in h.items())+sum(u*w*bil(k,l) for k,u in h.items() for l,w in h.items())
        c=[2*bil(i,i)-lap(i)-2*sum(w*bil(i,l) for l,w in h.items()) for i in range(-12,-17,-1)]
        return v,b,c
    ans=[]
    for T in terms:
        a=[F(0)]*10;A=F(0)
        for (d,ex),z in T.items():
            if not z:continue
            v,b,c=weight(d,ex);A+=z*v
            for k,(i,j) in enumerate(q.PAIRS):
                other=[u for u in range(5) if u!=i and u!=j]
                B=b+sum(c[u] for u in other)+2*sum(bil(-12-u,-12-v) for u,v in combinations(other,2))
                a[k]+=2*z*v*V[10+i]*V[10+j]*B
        ans.append(dict(kernel=str(A),adjoint=[str(x) for x in a]))
    return ans
def rows(m):
    from collections import defaultdict
    T=[defaultdict(F),defaultdict(F)]
    for d,p,l,w in q.blocks():
        for e,c in w.to_dict().items():T[l][d,e]+=F(c)*(m+1)**p/128
    return T
def check():
    data={}
    for m in [3,4,5]:
        T=rows(m);a=apply(m,T)
        V,_,_=geom(m,'gram')
        r=q.numeric(V[:10],m+1)
        assert all(F(t['kernel'])==b for t,b in zip(a,r))
        data[m+1]=dict(blocks=len(q.blocks()),monomials=[sum(bool(z) for z in t.values()) for t in T],FFf=a[0],FAf=a[1])
        print('CDR',m+1,data[m+1]['monomials'],str(a[0]['kernel']),str(a[1]['kernel']),flush=True)
    return json.dumps(data,indent=2)+'\n'
if __name__=='__main__':
    s=check()
    if '--save' in sys.argv:out.write_text(s)
    else:assert s==out.read_text()
