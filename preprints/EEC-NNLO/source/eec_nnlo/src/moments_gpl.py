"""Exact one-dimensional IBP in the Mellin-generating integral."""
import sympy as s
from moments_1d import a,gens,root,L,X,Y,Z,x,y,z,T
from collections import defaultdict,Counter
from functools import lru_cache
from math import comb
import json
DD={L:1/a,X:1/(1-a),Y:X/a,Z:Y/a,x:-1/(1+a),y:x/a,z:y/a,T:(-Y-X**2/2)/(a*(1-a))}
END={L:0,X:0,Y:s.zeta(2),Z:s.zeta(3),x:-s.log(2),y:-s.zeta(2)/2,z:-3*s.zeta(3)/4,T:0}
@lru_cache(None)
def left(h,n):
    # regularized coefficient of a^n without logarithms as a->0
    if s.sympify(h).has(L):return 0
    if n<0:return 0
    if h==1:return int(n==0)
    g=next(g for g in gens if h.has(g))
    def term(j):
        if g==T:return sum(s.Integer(-1)**k*comb(j-1,k-1)/k**3 for k in range(1,j+1))
        return s.Integer(-1 if g in (x,y,z) else 1)**j/(j**(1+((X,Y,Z,x,y,z).index(g))%3))
    return sum(term(j)*left(h/g,n-j) for j in range(1,n+1))

@lru_cache(None)
def right(h,n):
    """Coefficient of (1-a)^n log^0(1-a), with no negative powers."""
    if n<0:return 0
    if n==0:return s.sympify(h).subs(END)
    if h==1 or h==X:return 0
    if h==L:return -s.Rational(1,n)
    if h==Y:return -s.Rational(1,n*n)
    if h==Z:return (s.harmonic(n-1,2)-s.zeta(2))/n+s.harmonic(n-1)/n**2
    if h==T:
        # Li3(-a/(1-a))-Li3(-(1-a)/a)= -log(a/(1-a))^3/6-zeta2*log(a/(1-a))
        return left(T,n)-right(L**3,n)/6-s.zeta(2)*right(L,n)
    if h==x:return s.Rational(1,n*2**n)
    if h in (y,z):return -sum(right(x if h==y else y,k) for k in range(n))/s.Integer(n)
    g=next(g for g in gens if h.has(g))
    return sum(right(g,i)*right(h/g,n-i) for i in range(n+1))

def parts(expr):
    terms=s.Add.make_args(s.apart(expr,a))
    for t in terms:
        p,q=s.fraction(t)
        degree=s.Poly(q,a).degree()
        if degree==0:
            for (m,),c in s.Poly(t,a).terms():
                yield 0,-m,c
        else:
            b=next(b for b in (0,1,-1,2) if q.subs(a,b)==0)
            c=p/s.Poly(q,a).LC()
            assert not c.has(a)
            yield b,degree,c
def terms(expr):
    for term in s.Add.make_args(expr):
        mono,rational=term.as_independent(a,as_Add=False)
        if not mono.has(*gens):
            yield 1,term
        else:
            c,h=mono.as_coeff_Mul()
            assert not rational.has(*gens)
            yield h,c*rational
def weight(h):
    return sum(int(s.sympify(h).as_powers_dict().get(t,0))*w for t,w in zip(gens,(1,1,2,3,1,2,3,3)))

@lru_cache(None)
def shuffle(u,v):
    if not u:return Counter({v:1})
    if not v:return Counter({u:1})
    out=Counter()
    for t,m in shuffle(u[1:],v).items():out[(u[0],)+t]+=m
    for t,m in shuffle(u,v[1:]).items():out[(v[0],)+t]+=m
    return out

words={L:{(0,):1},X:{(1,):-1},Y:{(0,1):-1},Z:{(0,0,1):-1},
       x:{(-1,):-1},y:{(0,-1):-1},z:{(0,0,-1):-1},
       T:{(0,0,1):1,(0,1,1):-1,(1,0,1):-1,(1,1,1):1}}
@lru_cache(None)
def mon2words(h):
    if h==1:return {():1}
    g=next(g for g in gens if h.has(g))
    out=Counter()
    for u,f in mon2words(h/g).items():
        for v,b in words[g].items():
            for t,c in shuffle(u,v).items():out[t]+=f*b*c
    return out

def reduce(expr):
    M=defaultdict(int)
    const=0
    GPL=defaultdict(int)
    for h,r in terms(expr):
        M[h]+=r
    for wgt in range(4,-1,-1):
        for h in [t for t in M if weight(t)==wgt]:
            R=M.pop(h)
            P=0
            for b,n,c in parts(R):
                if n==1:
                    for wrd,m in mon2words(h).items():GPL[(b,)+wrd]+=m*c
                else:
                    d=c/(1-n)
                    P+=d*(a-b)**(1-n)
                    const+=d*((-1)**(n-1)*right(h,n-1) if b==1 else s.Integer(1-b)**(1-n)*right(h,0))
                    const-=d*(left(h,n-1) if b==0 else s.Integer(-b)**(1-n)*left(h,0))
            for g,k in DD.items():
                if s.sympify(h).has(g):
                    for h1,c1 in terms(s.expand_mul(s.diff(h,g)*k)):
                        M[h1]-=P*c1
    assert not M, M
    return s.expand(const),{u:v for u,v in GPL.items() if v}
def allreduce():
    data=json.loads((root/'data/moments_1d.json').read_text())
    inputs={v.name:v for v in (*gens,a)}
    out=[]
    for d in data:
        c,g=reduce(s.sympify(d,locals=inputs))
        print('boundary',c,'words',len(g),flush=True)
        print(g,flush=True)
        out.append([str(c),[[list(w),str(v)] for w,v in sorted(g.items())]])
    (root/'data/moments_gpl.json').write_text(json.dumps(out,indent=2))

if __name__=='__main__':
    allreduce()
