"""Triangular integral of singlet ggg Dalitz density for symmetric polynomial weights."""
import json
import sympy as s
from pathlib import Path
from functools import lru_cache
from collections import defaultdict
from math import comb,factorial
from moments_gpl import shuffle
from moments_v0 import M,at_one,finite
v,y,L,H,J=s.symbols('v y L H J')
x=1-v
w=v-y
ROOT=Path(__file__).resolve().parents[1]
# GPL at v, kernel dt/(t-b). Polynomials with rational coefficients may carry zeta values.
def times(a,b):
    ans=defaultdict(int)
    for u,c in a.items():
        for t,d in b.items():
            for r,n in shuffle(u,t).items():ans[r]+=c*d*n
    return dict(ans)
def logpow(b,i):
    return {(b,)*i:s.factorial(i)}
@lru_cache(None)
def inner(b,i,j):
    # integral from y=0 to v of log(y)^i D^j / (y, 1-y or v-y).
    out=defaultdict(int)
    def prepend(letter,poly,scale=1):
        for u,c in poly.items():out[(letter,)+u]+=scale*c
    if b==v-1:
        if i==0:
            f=[{():1},{(0,1):-1},{(0,1,0,1):2,(0,0,1,1):4}][j]
            prepend(1,f,-1)
        if i:
            prepend(1,inner(0,i-1,j),-i)
            prepend(1,inner(b,i-1,j),i)
        if j:
            prepend(1,times(logpow(1,1),inner(0,i,j-1)),-j)
            f=times(logpow(1,1),inner(b,i,j-1))
            prepend(1,f,j)
            prepend(0,f,-j)
            prepend(1,inner(b,i+1,j-1),j)
            prepend(2,inner(1,i+1,j-1),-j)
            prepend(2,inner(b,i+1,j-1),-j)
        return dict(out)
    if not j:
        if b==0:return {(0,)*(i+1):s.factorial(i)}
        if b==1:return {(1,)+(0,)*i:-s.factorial(i)}
        f=logpow(0,i+1)
        for h in range(1,i+1):
            f[(0,)*(i-h)]=s.factorial(i)*(-1)**h*s.zeta(h+1)
        return f
    if b in (0,1):
        prepend(0,times(logpow(1,1),inner(b,i,j-1)),-j)
        prepend(1,inner(b,i+1,j-1),j)
    else:
        if i:prepend(0,inner(v,i-1,j),i)
        prepend(0,inner(1,i+1,j-1),-j)
        prepend(1,inner(1,i+1,j-1),j)
    return dict(out)

def split(R,var,bs):
    for term in s.Add.make_args(s.apart(s.cancel(s.together(R)),var)):
        p,q=s.fraction(term)
        n=s.Poly(q,var).degree()
        if not n:
            for (i,),c in s.Poly(term,var).terms():yield 0,-i,c
        else:
            assert not p.has(var)
            b=next(u for u in bs if s.expand(q.subs(var,u))==0)
            yield b,n,s.cancel(p/s.Poly(q,var).LC())

@lru_cache(None)
def top(i,j,n):
    # Taylor coefficient about y=v in H=ln v and L=ln(1-v).
    if n<0 or n<j:return 0
    if i==j==0:return int(n==0)
    if j:
        return sum(top(i,j-1,n-k)*(L*(-1)**(k-1)/v**k+
            sum(top(1,0,h)/x**(k-h) for h in range(k)))/k for k in range(1,n+1))
    if i==1:return H if n==0 else s.Integer(-1)**(n-1)/(n*v**n)
    return sum(top(i-1,0,h)*top(1,0,n-h) for h in range(n+1))

def calc(weight):
    A=defaultdict(int)
    data=json.loads((ROOT/'results/amplitude_rational.json').read_text())
    for row in data:
        d,e,f=row['denominators']
        l,i,j=row['powers']
        A[l,i,j]+=weight*sum(c*x**a*y**b for c,a,b in row['numerator'])/(v**d*(1-y)**e*w**f)
    A[0,0,0]+=weight*s.Rational(2,3)
    B=defaultdict(int)
    for degree in range(4,-1,-1):
        for l,i,j in [key for key in A if key[0]+key[1]+2*key[2]==degree]:
            R=A.pop((l,i,j))
            P=0
            B0=0
            for b,n,c in split(R,y,(0,1,v,v-1)):
                if n==1:
                    val=times(logpow(1,l),inner(b,i,j))
                    for u,g in val.items():B[u]+=g*c*(1 if b==0 or b==v-1 else -1)
                else:
                    assert b!=0 or n<=0
                    k=c/(1-n)
                    P+=k*(y-b)**(1-n)
                    hi=top(i,j,n-1) if b==v else (v-b)**(1-n)*top(i,j,0)
                    B0+=k*hi
                    if not i and b!=0:
                        # lower end y=0 gives D = Li2(v) at log^0.
                        for u,g in times(logpow(1,l),[ {():1},{(0,1):-1},{(0,1,0,1):2,(0,0,1,1):4} ][j]).items():
                            B[u]-=k*(-s.sympify(b))**(1-n)*g
            for (h,k),g in s.Poly(s.expand_mul(B0)*L**l,L,H).terms():
                for u,f in times(logpow(1,h),logpow(0,k)).items():B[u]+=g*f
            if i:A[l,i-1,j]-=P*i/y
            if j:
                A[l+1,i,j-1]-=P*j/y
                A[l,i+1,j-1]-=P*j/(1-y)
    assert not A
    return {u:s.cancel(s.together(c))/8 for u,c in B.items() if c!=0}
def outer(B):
    result=0
    for word,c in B.items():
        for b,n,g in split(c,v,(0,1)):
            if n==1:result+=g*at_one((b,)+word)
            elif b==0:result+=g*M(1-n,word)
            else:
                result+=(-1)**n*g*sum(M(1-n,tuple(1-u for u in word[:j]))*at_one(word[j:]) for j in range(len(word)+1))
    return s.expand(result)
if __name__=='__main__':
    out={}
    num=json.loads((ROOT/"results/amplitude_dalitz.json").read_text())["50"]
    for name,weight in [('inclusive',1),('self_contact',((x+y)**2+(1-x)**2+(1-y)**2)/4)]:
        B=calc(weight)
        (ROOT/f'data/moments_ggg_{name}.json').write_text(json.dumps([[list(k),str(f)] for k,f in B.items()],indent=1))
        print('basis',len(B),flush=True)
        z=outer(B)
        print(name,z,z.evalf(30),flush=True)

        err=(z-s.Rational(num[name])).evalf(20)
        assert abs(err)<s.Rational(1,10**16)
        if name=='inclusive':
            assert s.expand(z+s.Rational(31,12)-41*s.pi**2/144+8*s.zeta(3)/3-7*s.pi**4/720+s.pi**2*s.zeta(3)/6-25*s.zeta(5)/6)==0
        out[name]=dict(exact=str(z),decimal=str(z.evalf(50)),exact_minus_dalitz50=str(err))
    (ROOT/'results/moments_ggg.json').write_text(json.dumps(out,indent=2))
