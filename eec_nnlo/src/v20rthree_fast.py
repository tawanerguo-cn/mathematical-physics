"""Reusable source-derivative polynomial in n,b for the v3-positive region.

All v3 multiplicity normalization is included. The large zero-source V power
is formed only after all trace records sharing a derivative pattern have been
summed; exact A, B, D and R factors are removed before powering.
"""
from math import prod, factorial, comb
from collections import Counter,defaultdict
from functools import lru_cache
import v20rthree as R

E,P,Q=R.E,R.Poly,R.Q


@lru_cache(1)
def jets(e,gauge):
    return E.scaled(e,gauge,True)


class Template:
    def __init__(self,ext,rows,col,gauge=4):
        self.ext=tuple(ext)
        self.gauge,self.col=gauge,col
        k=self.k=ext.count(3)
        e=self.e=tuple(t for t in ext if t!=3)
        self.norm=prod(factorial(j-1) for j in Counter(e).values())
        self.dim=len(set(e))+2
        r=E.ring()
        x,y,*_=r.gens()
        n,b=r.gens()[-2:]
        self.nvar=str(n)
        assert self.dim<=10
        o,zero=r.constant(1),r.constant(0)
        A,B,D,V=jets(e,gauge)
        v0=V.get(E.ZERO,zero)
        removed=[]
        for f in [A[E.ZERO],B[E.ZERO],D[E.ZERO],1+x+y]:
            if v0 and not v0%f:
                v0=v0//f
                removed.append(1)
            else:
                removed.append(0)
        self.removed=removed
        self.v0=v0
        self.vpow=zero
        self.last=0
        src=defaultdict(lambda:zero)
        for c,j,m,p,q in rows:
            if c==col:
                m=tuple(map(int,m))
                src[m]+=b**j*Q(p,q)*(-1)**sum(m)*prod(map(factorial,m))

        @lru_cache(None)
        def delta(m,l,kind):
            F=V if kind=="V" else D
            if not l:
                return zero if any(m) else o
            if l==1:
                return F.get(m,zero) if any(m) else zero
            return sum((F[z]*delta(E.sub(m,z),l-1,kind)
                        for z in E.parts(m) if any(z) and z in F),zero)

        @lru_cache(None)
        def attach(m):
            a,d=sum(m[1:4]),sum(m[4:7])
            s=sum(m[7:])
            if m[0]:
                return ()
            p=prod((A[tuple(int(i==j) for j in range(10))]**m[i] for i in (1,2,3) if m[i]),start=o)
            p*=prod((B[tuple(int(i==j) for j in range(10))]**m[i] for i in (4,5,6) if m[i]),start=o)
            p*=prod((k-3-n-2*b-j for j in range(a)),start=o)
            p*=prod((k-3-n-2*b-j for j in range(d)),start=o)
            p*=Q(1,prod(map(factorial,m[1:7])))
            out=[]
            for l in range((s+1)//2,s+1):
                v=delta((0,)*7+m[7:],l,"D")
                if v:
                    v*=prod((-1-n-b-j for j in range(l)),start=o)*Q(1,factorial(l))
                    out.append((a,d,l,p*v))
            return out

        # The combinatorial factor binomial(n,j) is applied at specialization.
        table=defaultdict(lambda:zero)
        for m,p in src.items():
            for q in E.parts(m):
                if m[0]!=q[0]:
                    continue
                for j in range(int(any(q)),sum(q)+1):
                    pol=delta(q,j,"V")
                    if pol:
                        for i,d,l,v in attach(E.sub(m,q)):
                            table[j,i,d,l]+=p*pol*v
        self.table={key:q for key,q in table.items() if q}

    def specialize(self,n):
        assert n>=0
        k=self.k
        a,b,d,r=self.removed
        zero=E.ring().constant(0)
        acc=defaultdict(lambda:zero)
        # Reuse the previous largest power when n increases by one.
        def power(j):
            if not j:
                return E.ring().constant(1)
            if self.last and j>=self.last:
                return self.vpow*self.v0**(j-self.last)
            return self.v0**j
        terms={}
        for (j,i,l,t),poly in self.table.items():
            if j>n:
                continue
            if n-j not in terms:
                terms[n-j]=power(n-j)
            deg=3+n-k
            key=(r*(n-j),deg+i-a*(n-j),deg+l-b*(n-j),1+n+t-d*(n-j))
            acc[key]+=poly.subs({self.nvar:n})*terms[n-j]*comb(n,j)
        if terms:
            self.last=max(terms)
            self.vpow=terms[self.last]
        pref=E.falling(k-3,-2,n)/factorial(n)/self.norm
        out=defaultdict(dict)
        for (h,a,b,c),poly in acc.items():
            rows=defaultdict(list)
            for m,t in poly.terms():
                assert not any(m[self.dim:-1])
                v=rows[tuple(map(int,m[:self.dim]))]
                j=int(m[-1])
                if len(v)<=j:
                    v.extend([0]*(j+1-len(v)))
                v[j]=t
            for m,p in rows.items():
                out[h][(a,b,c),m]=pref*P(p)
        return dict(out)

    def expression(self,O,T):
        U=(O.units if isinstance(O,R.K.Folded) else O.unit)[0]
        terms={h:O.expression(t) for h,t in T.items()}
        maxpole=max((s for H,s in terms.values()),default=0)
        den=R.Rat(R.rising_ratio(self.k).coeffs())
        out=defaultdict(P)
        for h,(H,s) in terms.items():
            c,v=E.power(U,h-2*self.k)
            for key,p in H.items():
                t=R.Rat([0]*(maxpole-s)+p.coeffs())*c/den
                out[E.plus(key,v)]+=P(t.coeffs())
        return {k:v for k,v in out.items() if v},maxpole
