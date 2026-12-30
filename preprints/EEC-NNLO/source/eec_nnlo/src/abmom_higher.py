"""Exact moments z^j(1-z), j=2,3, of the two secondary detectors."""
import sympy as s
from functools import lru_cache
from collections import defaultdict
import json
from abmom_exact import ROOT,H,primary,outer,split,r,x,q,alph,times,clean,add,pole,generate
w,R,K,Y,T=s.symbols('w R K Y T')
rho=1-r*r
rx=1-r*r*x*x
wx=rho*x*x/rx
A,B=s.symbols('A B')
one={():1}
log={(-1,):1,(1,):1,(q,):-1,(-q,):-1}
h={(-q,):s.Rational(1,2),(q,):-s.Rational(1,2)}

@lru_cache(None)
def L(n):
    if n==1:return K
    return (R**(1-n)+(2*n-3)*L(n-1))/(2*(n-1)*(R+r*r*w))

@lru_cache(None)
def average(a,b):
    # Q_ab for 0<=a<=b and b-a<=2. Only Q_02 needs a=0 here.
    assert 0<=a<=b and b-a<=2
    if a==0:
        assert b==2
        return 1/R
    n=a+b
    poly=T**(a-1)*[1,s.Rational(1,2),s.Rational(1,2)-T][b-a]
    poly*=s.factorial(n-1)/(s.factorial(a-1)*s.factorial(b-1))
    pol=poly.subs(T,(Y-R)/(4*r*r*w))
    pol*=sum(s.binomial(n-1,2*j+1)*(1-Y)**j for j in range(n//2))/(n-1)
    return sum(c*L(n-1-j) for (j,),c in s.Poly(pol,Y).terms())

@lru_cache(None)
def projections(n):
    # (R w)^n times the three possible angular contractions.
    k=average(n,n)
    h=(k-2*average(n-1,n)+average(n-2,n))/r**2
    diff=(average(n-1,n-1)-average(n-2,n))/r**2
    return tuple(s.factor((R*w)**n*j) for j in (k,3*h-k,12*h+6*diff/w))

def kernels(n):
    f=[]
    for z in projections(n):
        back=s.cancel(z.subs({w:1,R:rho,K:A/r}))
        real=s.cancel(z.subs({w:wx,R:rho,K:rx*B/(rho*r*x)}))
        f.append(s.factor(back-real))
    assert s.cancel(projections(n)[2].subs({w:1,R:rho,K:A/r}))==0
    M=[3*(3-2*w)*(2-3*w)/((1-w)*w**3),2*(3-2*w)*(2*w*w-6*w+3)/((1-w)*w**4)]
    U=[(6-5*w)/(w**2*(1-w)), 2*(3-w)/w**3]
    M,U=[[s.factor(t.subs(w,wx)*wx.diff(x)) for t in row] for row in [M,U]]
    for i in (0,1):
        a=log if i else one
        for key,j in [(0,M[i]*f[0]),(1,M[i]*f[1]+U[i]*f[2])]:
            z=s.Poly(s.cancel(j),A,B)
            for (a1,b1),val in z.terms():
                assert a1+b1<=1
                yield key,H if a1 else one,times(a,h) if b1 else a,val

def inner(n):
    rows=[defaultdict(int),defaultdict(int)]
    for key,pre,g,val in kernels(n):
        k=defaultdict(int)
        for b,j,c in split(val,x,alph):
            for word,d in g.items():add(k,pole(b,j,word),c*d)
        add(rows[key],times(pre,k))
    return list(map(clean,rows))

@lru_cache(None)
def repl():
    known={(-1,):s.log(2)}
    for i in range(2,6): generate(i,known)
    return {s.Symbol('G'+''.join('M' if e==-1 else str(e) for e in w)):c for w,c in known.items()}

def exact(n):
    J,P=inner(n)
    print(n,'inner',len(J),len(P),flush=True)
    I,A=primary()
    T=defaultdict(int)
    add(T,times(I,J),r*r/6)
    add(T,times(A,P),r*r/6)
    gpl=clean(T)
    print(n,'outer',len(gpl),flush=True)
    (ROOT/f'results/abmom_gpl_{n}.json').write_text(json.dumps([[list(k),str(f)] for k,f in gpl.items()],indent=1))
    z=outer(gpl)
    z=s.expand(z.xreplace(repl()))
    assert not z.free_symbols
    print(n,'real_subtracted',z,z.evalf(35),flush=True)
    return z

def run():
    first=json.loads((ROOT/'results/abmom_exact.json').read_text())
    out=[first]
    ref=json.loads((ROOT/'results/moments_secondary.json').read_text())
    prior=s.sympify(first['real_subtracted'])
    for n in (2,3):
        raw=exact(n)
        val=s.expand(raw-prior)
        B=s.sympify(ref[n-1]['SS'][1]['exact'])/6
        res=s.expand(val+3*B/2)
        print(n,'total',res,res.evalf(45),flush=True)
        out.append(dict(Bss=str(B),real_subtracted=str(val),total=str(res),decimal=str(res.evalf(55))))
        prior=raw
        (ROOT/'results/abmom_higher.json').write_text(json.dumps(out,indent=2))

if __name__=='__main__':run()
