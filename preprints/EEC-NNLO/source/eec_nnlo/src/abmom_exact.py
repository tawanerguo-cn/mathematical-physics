"""Closed-form first weighted moment of secondary pairs with a corrected vector decay."""
import json,sympy as s
from collections import defaultdict
from functools import lru_cache
from moments_ggg_weight import G,outer,split,shuffle,v as r
from moments_euler import generate
from abmom import ROOT
Q=s.Rational
x=s.symbols('x')
q=1/r
alph=(0,1,-1,q,-q)
H={(-1,):Q(1,2),(1,):-Q(1,2)}

def add(acc,a,b=1):
    for w,c in a.items():acc[w]+=b*c
def times(a,b):
    out=defaultdict(int)
    for u,c in a.items():
        for v,d in b.items():add(out,shuffle(u,v),c*d)
    return dict(out)
def clean(a):
    return {w:j for w,t in a.items() if (j:=s.cancel(s.together(t)))!=0}

@lru_cache(None)
def dlog(a,b):
    # (a-b) is an integer multiple of 1, r^-1, or 1 +/- r^-1.
    if a==b or (a not in (q,-q) and b not in (q,-q)):return {}
    if a not in (q,-q):a,b=b,a
    if b in (q,-q,0):return {0:-1}
    return {0:-1,(1 if a==q else -1)*b:1}
@lru_cache(None)
def family(w):
    # Convert regularized endpoint G(w(r);1) to alphabet 0,1,-1 in r.
    if not any(h in (q,-q) for h in w):return {():G(w)}
    out=defaultdict(int)
    for j,b in enumerate(w):
        a=w[j-1] if j else 1
        c=w[j+1] if j+1<len(w) else 0
        d=defaultdict(int)
        add(d,{(k,):v for k,v in dlog(a,b).items()})
        add(d,{(k,):v for k,v in dlog(c,b).items()},-1)
        for u,val in family(w[:j]+w[j+1:]).items():
            for t,f in d.items():out[t+u]+=f*val
    return {w:s.expand(c) for w,c in out.items() if c}
@lru_cache(None)
def coeff(w,n,j=0):
    if n<0 or j>len(w):return s.Integer(0)
    if n==0:return 1/s.factorial(j) if j==len(w) and all(not t for t in w) else s.Integer(0)
    if not w:return s.Integer(0)
    b=w[0]
    if b==0:d=coeff(w[1:],n,j)
    else:d=-sum(s.sympify(b)**(k-n)*coeff(w[1:],k,j) for k in range(n))
    return (d-(j+1)*coeff(w,n,j+1))/n

@lru_cache(None)
def decomp(b,n,c):
    return tuple(split((x-b)**(1-n)/(x-c),x,alph))
@lru_cache(None)
def pole(b,n,w):
    if n==1:return family((b,)+w)
    out=defaultdict(int)
    if b==1:
        for j in range(len(w)+1):
            add(out,family(w[j:]),s.Integer(-1)**(n-1)*coeff(tuple(1-u for u in w[:j]),n-1))
    else:add(out,family(w),(1-s.sympify(b))**(1-n))
    if b==0:out[()]-=coeff(w,n-1)
    elif not w:out[()]-=(-s.sympify(b))**(1-n)
    if w:
        for y,m,g in decomp(b,n,w[0]):add(out,pole(y,m,w[1:]),-g)
    return {w:c/s.Integer(1-n) for w,c in out.items() if c}

def direct(m,j):
    return outer({():m[0].subs(x,r)*(1-r)*r**j,(1,):m[1].subs(x,r)*(1-r)*r**j})
def moving(m):
    R=1-r**2
    w=R*x**2/(1-r**2*x**2)
    log={(-1,):1,(1,):1,(q,):-1,(-q,):-1}
    h={(-q,):Q(1,2),(q,):-Q(1,2)}
    ret=defaultdict(int)
    for i,curve in enumerate(m):
        a=log if i else {():1}
        f=curve.subs(x,w)*w.diff(x)*r
        for b,scale,pre in [(a,1,H),(times(a,h),-x,{():1})]:
            t=defaultdict(int)
            for place,n,c in split(s.cancel(s.together(f*scale)),x,alph):
                for word,g in b.items():add(t,pole(place,n,word),c*g)
            add(ret,times(t,pre))
    return clean(ret)

def primary():
    x=2/(1+r)
    L=s.symbols('L')
    a=r*r-1; t=(a-2)*L+6*r; u=(a*a+2)*L+2*r**3-6*r
    i=[4*L/r,-4*L/r,2*(1-a)*L/r-4,a*L/r,a*a*L/(4*r)]
    p=[-16*t,16*t,8*u,-4*a*t,-a*a*t]
    sumk=lambda h:sum(c*x**k/k for k,c in enumerate(h,2))
    def linear(f):
        g=defaultdict(int)
        add(g,{():f.subs(L,0)})
        add(g,H,2*f.diff(L))
        return clean(g)
    return linear(sumk(i)),linear(sumk(p)/(32*r**3))
def compute():
    m=[3*(3-2*x)*(2-3*x)/((1-x)*x**3),2*(3-2*x)*(2*x*x-6*x+3)/((1-x)*x**4)]
    u=[(6-5*x)/(x**2*(1-x)), 2*(3-x)/x**3]
    M,U=map(moving,[m,u])
    m0,m1,u0,u1=[direct(h,j) for h in [m,u] for j in (0,1)]
    print('constants',m0,m1,u0,u1,flush=True)
    print('moving terms',len(M),len(U),flush=True)
    I,A=primary()
    R=1-r**2
    D={w:c/r for w,c in H.items()}
    J=defaultdict(int)
    add(J,M,3/r**2-1)
    add(J,U,12/r**2)
    J[()]-=3*(m0+2*m1+8*u1)
    add(J,D,3*(2*m1-4*u0+8*u1))
    T=defaultdict(int)
    add(T,times(I,M),R/6)
    add(T,times(A,J),R/6)
    out=clean(T)
    (ROOT/'results/abmom_gpl.json').write_text(json.dumps([[list(k),str(f)] for k,f in out.items()],indent=1))
    print('outer',len(out),flush=True)
    z=outer(out)
    print('reduced outer',len(z.free_symbols),flush=True)
    known={(-1,):s.log(2)}
    for i in range(2,6):generate(i,known)
    repl={s.Symbol('G'+''.join('M' if e==-1 else str(e) for e in w)):c for w,c in known.items()}
    z=s.expand(z.xreplace(repl))
    print('real',z,z.evalf(35),flush=True)
    b=s.expand((Q(142,135)+7*s.pi**2/18-18*s.zeta(3)/5)/6)
    res=s.expand(z+3*b/2)
    print('total',res,res.evalf(35),flush=True)
    (ROOT/'results/abmom_exact.json').write_text(json.dumps(dict(Bss=str(b),real_subtracted=str(z),total=str(res),decimal=str(res.evalf(55))),indent=2))
if __name__=='__main__':compute()
