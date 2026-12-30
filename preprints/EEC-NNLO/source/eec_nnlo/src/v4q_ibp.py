"""One-loop tensor and simplex-IBP reduction at any rational kinematics.
Coefficients in Q(eps). Scalar basis includes finite D+2 boxes and pentagons.
No small-eps truncation in the reduction. See derivations/v4q.md.
"""
from collections import defaultdict, Counter
from functools import lru_cache
from itertools import combinations
from math import prod
from pathlib import Path
import json, gzip, sys, time
from flint import fmpq as F, fmpq_poly as Q, fmpq_mat as Mat
ROOT=Path(__file__).resolve().parents[1]
EDGES=tuple(combinations(range(4),2))
EPS=Q([0,1]);D=Q([4,-2]);Q1=Q([1])
POINTS=[(2,2,10,2,8,10),(8,5,6,4,9,7),(31,17,23,13,19,11)]
def point(p):
    return tuple(F(i,sum(p)) for i in p)
def simp(a,b):
    if not a:return Q(),Q1
    if not b:raise ZeroDivisionError()
    if b.is_one():return a,Q1
    g=a.gcd(b)
    r=b.leading_coefficient()/g.leading_coefficient()
    return (a//g)/r,(b//g)/r
def add(u,v):
    a,b=u;c,d=v
    if not a:return v
    if not c:return u
    if b==d:return simp(a+c,b)
    return simp(a*d+b*c,b*d)
def plus(terms):
    """Linear combination over rational functions of epsilon."""
    out={}
    for scale,w in terms:
        if not scale:continue
        if isinstance(scale,tuple):p,q=scale
        else:p,q=scale,1
        for master,(a,b) in w.items():
            term=(a*p,b*q)
            out[master]=add(out[master],term) if master in out else simp(*term)
    return {i:v for i,v in out.items() if v[0]}
def scalar(m):return {m:(Q1,Q1)}
def serial(v):
    a,b=v
    return [[int(t) for t in pol] for pol in (a.numer()*b.denom(),b.numer()*a.denom())]

class Reduction:
    def __init__(self,S):
        self.S=tuple(S)
        self.mass={m:sum((s for (i,j),s in zip(EDGES,S) if m>>i&1 and m>>j&1),F(0)) for m in range(16)}
        self.pi={(i,m):sum((s for e,s in zip(EDGES,S) if i in e and m>>(sum(e)-i)&1),F(0))
                 for i in range(4) for m in range(16)}
        for i in range(4):self.mass[-(1<<i)]=self.pi[i,15]
        # Per-point memoization, released together with the point.
        for name in ('geometry','mom','linear','tensor'):
            setattr(self,name,lru_cache(None)(getattr(self,name)))
    def geometry(self,M):
        r=M[1:]
        z=M[0]
        p=[self.mass[i^z] for i in r]
        g=Mat([[p[i]+p[j]-self.mass[a^b] for j,b in enumerate(r)] for i,a in enumerate(r)])
        h=g.inv()
        b=[sum(h[i,j]*v for j,v in enumerate(p)) for i in range(len(p))]
        return p,h,b,sum(x*y for x,y in zip(p,b))
    def mom(self,M,k,w):
        """Moment with numerator product(x_j for j in w), j a routing mask."""
        n=len(M)
        if n<=1 or not self.mass[M[0]^M[-1]]:return {}
        def face(j,u):
            return {} if j in u else self.mom(tuple(t for t in M if t!=j),k,u)
        if w:
            v,u=w[-1],w[:-1]
            if M[0] in w:
                t=list(w);t.remove(M[0]);u=tuple(t)
                return plus([(1,self.mom(M,k,u))]+[(-1,self.mom(M,k,u+(a,))) for a in M[1:]])
            p,h,b,_=self.geometry(M)
            i=M.index(v)-1
            parts=[(b[i],self.mom(M,k,u))]
            for j,a in enumerate(M[1:]):
                parts.extend([(h[i,j],face(M[0],u)),(-h[i,j],face(a,u))])
                if a in u:
                    t=list(u);t.remove(a)
                    parts.append((h[i,j]*u.count(a),self.mom(M,k+1,tuple(t))))
            return plus(parts)
        if k>int(n>=4):
            # Dimension downshift n<=3 from k>=1, and n>=4 from k>=2.
            return plus([((1,D+2*k-n-1),plus([(self.mass[a^M[0]],self.mom(M,k-1,(a,))) for a in M[1:]]
                                    +[(-1,self.mom(M[1:],k-1,()))]))])
        if n==2:return scalar((0,M[0]^M[1]))
        if n==3:
            masses=sorted(i^j for i,j in combinations(M,2) if self.mass[i^j])
            if len(masses)==3:return scalar((0,*masses))
            a=masses[0];b=masses[1] if len(masses)==2 else 0
            diff=self.mass[a]-self.mass[b]
            if not diff:raise ValueError('coincident triangle masses, choose generic point')
            # one and two-mass triangles in terms of bubbles
            c=(Q([1,-2]),EPS*diff)
            return plus([(c,scalar((0,a))),((-c[0],c[1]),scalar((0,b)) if b else {})])
        if k==1:return scalar((1,*M))
        assert k==0 and n in (4,5)
        # Dimension upshift to quasi-finite boxes and pentagons.
        p,h,b,t=self.geometry(M)
        parts=[((D+1-n,t),self.mom(M,1,())),((1-sum(b))/t,face(M[0],()))]
        for j,a in enumerate(M[1:]):parts.append((b[j]/t,face(a,())))
        return plus(parts)
    def linear(self,M,I,k,w):
        """Linear factors (2*l.p_i) with moments of the shifted loop."""
        if not I:return self.mom(M,k,w)
        i=I[-1];U=I[:-1]
        parts=[(-self.pi[i,a],self.linear(M,U,k,tuple(sorted(w+(a,)))))
               for a in M if self.pi[i,a]]
        for j in set(U):
            if j==i:continue
            v=list(U);v.remove(j)
            parts.append((-U.count(j)*self.pi[i,1<<j],self.linear(M,tuple(v),k+1,w)))
        return plus(parts)
    def tensor(self,M,r,I):
        if len(M)<2:return {}
        if r==0:return self.linear(M,I,0,())
        # l^2 = d_a - P_a^2 - 2*l.P_a
        a=M[0]
        parts=[(1,self.tensor(M[1:],r-1,I))]
        if a:
            parts.append((-self.mass[a],self.tensor(M,r-1,I)))
            for i in range(4):
                if a>>i&1:parts.append((-1,self.tensor(M,r-1,tuple(sorted(I+(i,))))))
        return plus(parts)
    def reduce(self,obj):
        by=defaultdict(lambda:defaultdict(F))
        scale=F(*obj.get('multiplier',[1,1]))
        # Tabulate coefficients in powers of D before the IBP.
        cache={}
        for c,ext,m,ts in obj['rows']:
            M=tuple(m)
            factor=scale/prod(self.mass[i] for i in ext)
            for t in ts:
                if len(t)==4:p,q,d,e=t
                else:p,q,d,*e=t
                key=tuple(e[:6])
                if key not in cache:cache[key]=prod((s**i for s,i in zip(self.S,key) if i),start=F(1))
                by[c,M,tuple(e[6:])][d]+=F(p,q)*cache[key]*factor
        groups=defaultdict(list)
        pw={i:D**i for i in range(12)}
        for (c,M,E),terms in by.items():
            f=sum((u*pw[d] for d,u in terms.items()),Q())
            if f:
                I=tuple(i for i,j in enumerate(E[1:]) for _ in range(j))
                groups[c].append((f,self.tensor(M,E[0],I)))
        return {c:plus(v) for c,v in groups.items()}

def poles(masters):
    """Strip exp(-gamma eps). Return eps^-2, eps^-1 and logs of invariant masks."""
    z=defaultdict(F)
    for m,(a,b) in masters.items():
        if len(m)!=2:
            assert b[0]
            continue
        if b[0]:
            z['single']+=a[0]/b[0]
        else:
            assert b[1]
            r=a[0]/b[1]
            z['double']+=r
            z['single']+=2*r+(a[1]-r*b[2])/b[1]
            z[m[1]]-=r
    return {key:v for key,v in z.items() if v}

def load(suffix):
    with gzip.open(ROOT/'results'/('v4'+suffix+'.json.gz'),'rt') as f:return json.load(f)
def encode(reduced):
    return {c:[(m,*serial(f)) for m,f in sorted(tab.items())] for c,tab in reduced.items()}
if __name__=='__main__':
    args=sys.argv[1:]
    obj=load(args[0] if args else 'q_kernel')
    S=point(POINTS[int(args[1]) if len(args)>1 else 1])
    r=Reduction(S)
    t=time.monotonic()
    ans=r.reduce(obj)
    for c,u in ans.items():print(c,len(u),poles(u))
    print(time.monotonic()-t)
