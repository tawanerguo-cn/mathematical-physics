"""Tangential iterated integrals of rational one-forms along the positive ray.

A letter is a pair (P,Q) of polynomials in ascending order, denoting P(x) dx/Q(x).
All interior singularities use matched real regularized values. A physical
combination is checked by prefix-wise cancellation of every crossing residue.
"""
from functools import lru_cache
from collections import defaultdict
from math import ceil,factorial
import sympy as sy
import mpmath as mp
t=sy.Symbol('t')
def rational_letter(n,d):
    return sy.Tuple(sy.Tuple(*(sy.Rational(str(v))for v in n)),
                    sy.Tuple(*(sy.Rational(str(v))for v in d)))
def linear(a):
    return rational_letter([1],[-a,1])

def _mp(q,dps):
    if q.is_Rational:return mp.mpf(int(q.p))/int(q.q)
    return mp.mpf(str(q.evalf(dps+10)))
def _poly(a,x):
    return sum(v*x**j for j,v in enumerate(a))
@lru_cache(None)
def transformed(letter):
    p,q=letter
    z=t/(1-t)
    a,b=sy.fraction(sy.cancel(_poly(p,z)/_poly(q,z)/(1-t)**2))
    a,b=sy.Poly(a,t),sy.Poly(b,t)
    roots=sy.roots(b,t)
    if sum(roots.values())!=b.degree()or any(v!=1 for v in roots.values()):
        raise ValueError(('Expected simple algebraic poles',letter))
    return a,b,tuple(roots)
@lru_cache(None)
def expand_at(letter,a,step):
    p,q,_=transformed(letter)
    n,d=sy.fraction(sy.cancel(t*step*p.as_expr().subs(t,a+step*t)/q.as_expr().subs(t,a+step*t)))
    n,d=sy.Poly(n,t),sy.Poly(d,t)
    q0=d.nth(0)
    assert q0
    return tuple(u/q0 for u in n.all_coeffs()[::-1]),tuple(u/q0 for u in d.all_coeffs()[::-1])

class Numeric:
    def __init__(self,letters,dps):
        self.dps=dps
        roots={sy.S.Zero,sy.S.One}
        for a in letters:roots.update(transformed(a)[2])
        pos=sorted([r for r in roots if r.is_real and 0<=r<=1],key=float)
        self.physical=pos[1:-1]
        self.intervals=[]
        def split(a,b):
            def rad(x):return min(abs(complex(v-x))for v in roots if v!=x)
            ratio=float(b-a)/(2*min(rad(a),rad(b)))
            if ratio>.6:
                m=(a+b)/2
                split(a,m);split(m,b)
            else:self.intervals.append((a,b,ratio))
        for a,b in zip(pos,pos[1:]):split(a,b)

    def _segment(self,a,b,ratio,words):
        # Radius test is done relative to the nearest other singularity.
        K=ceil((self.dps+15)/(-mp.log10(ratio)))+8
        def from_side(a,step,keys):
            L=mp.log(abs(_mp(step,self.dps)))
            @lru_cache(None)
            def letter(z):
                n,d=expand_at(z,a,step)
                return tuple(_mp(x,self.dps)for x in n),tuple(_mp(x,self.dps)for x in d)
            @lru_cache(None)
            def expand(w):
                if not w:return [[mp.mpf(1)]]+[[mp.mpf(0)]for _ in range(K)]
                n,d=letter(w[0])
                Q=expand(w[1:]);m=len(w)
                residue=mp.fprod(letter(z)[0][0]for z in w)
                # dlog tangent normalized in t, not in the subinterval coordinate.
                c=[[residue*L**(m-i)/(factorial(i)*factorial(m-i))for i in range(m+1)]]
                for j in range(1,K+1):
                    row=[mp.mpf(0)]*(m+1)
                    for k in range(m-1,-1,-1):
                        v=sum(n[i]*Q[j-i][k]for i in range(min(j+1,len(n)))if n[i])
                        v-=sum(d[i]*((j-i)*c[j-i][k]+(k+1)*c[j-i][k+1]) for i in range(1,min(j+1,len(d)))if d[i])
                        row[k]=(v-(k+1)*row[k+1])/j
                    c.append(row)
                return c
            V={w:mp.fsum(z[0] for z in expand(w))for w in keys}
            expand.cache_clear()
            return V
        pref={w[:i][::-1]for w in words for i in range(len(w)+1)}
        suff={w[i:]for w in words for i in range(len(w)+1)}
        D=from_side(a,(b-a)/2,suff)
        F=from_side(b,(a-b)/2,pref)
        return {w:mp.fsum((-1)**i*F[w[:i][::-1]]*D[w[i:]]for i in range(len(w)+1))for w in words}

    def run(self,words,check=None):
        with mp.workdps(self.dps+15):
            allkeys={w[i:]for w in words for i in range(len(w)+1)}|{()}
            parts={w[:i]for w in allkeys for i in range(len(w)+1)}
            value={w:mp.mpf(1) if not w else mp.mpf(0) for w in allkeys}
            for a,b,r in self.intervals:
                local=self._segment(a,b,r,parts)
                value={w:mp.fsum(local[w[:i]]*value[w[i:]]for i in range(len(w)+1))for w in allkeys}
                if check and b in self.physical:check(b,value)
            return value

class RayGPL(sy.Function):
    """Finite part on (0,+infinity), with unit endpoint tangents."""
    is_real=True
    @classmethod
    def eval(cls,*letters):
        if not letters:return sy.S.One
    def _eval_evalf(self,prec):
        dps=int(prec*.30103)+4
        q=Numeric(self.args,dps).run([self.args])
        return sy.Float(mp.nstr(q[self.args],dps),precision=prec)

def from_terms(rows,K,check=True,details=None,dps=35):
    """Rows are (power, word, exact coefficient), including incoming periods."""
    T=defaultdict(int)
    for k,w,c in rows:T[k,tuple(w)]+=c
    T={k:sy.expand(v) for k,v in T.items() if sy.expand(v)}
    words={w for k,w in T}
    letters={a for w in words for a in w}
    P=Numeric(letters,dps) if check else None
    counts=[]
    def verify(a,V):
        pieces=defaultdict(list)
        for (k,w),c in T.items():
            for i,s in enumerate(w):
                if a in transformed(s)[2]:
                    v=expand_at(s,a,sy.S.One)[0][0]
                    pieces[k,w[:i]].append(_mp(v*c,dps)*V[w[i+1:]])
        for key,vals in pieces.items():
            err=abs(mp.fsum(vals))/max(mp.mpf(1),mp.fsum(map(abs,vals)))
            if err>mp.power(10,-dps):raise ArithmeticError(('nonremovable crossing or insufficient precision',a,key,mp.nstr(err)))
            counts.append(err)
    if check and P.physical:P.run(words,verify)
    Y=[sy.S.Zero]*(K+1)
    for (k,w),v in T.items():Y[k]+=v*RayGPL(*w)
    if details is not None:
        details.update(words=len(T),method="rational RayGPL",crossing_checks=len(counts),
                       crossing_digits=dps if counts else None,crossing_max_relative=mp.nstr(max(counts,default=0),6),
                       active=sorted(map(str,letters)))
    return list(map(sy.expand,Y))
def numeric(values,dps=35):
    """Simultaneous evaluation sharing all prefixes and suffixes."""
    values=list(map(sy.sympify,values))
    atoms=set().union(*(v.atoms(RayGPL) for v in values))
    if not atoms:return [u.evalf(dps)for u in values]
    P=Numeric({a for w in atoms for a in w.args},dps+8)
    V=P.run([w.args for w in atoms])
    S={w:sy.Float(mp.nstr(V[w.args],dps+8),dps+8)for w in atoms}
    return [u.xreplace(S).evalf(dps)for u in values]

