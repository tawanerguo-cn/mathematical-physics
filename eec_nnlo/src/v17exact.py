"""Closed all-angle integration of the quotient RR highest pole."""
from v17simplex import *
import sympy as s
Z,L,M,D=s.symbols('z L M D')
R=s.Rational
def pf(m,h):
    # x^m (1-x)^h onto powers of x (key 0) and 1-x (key 1).
    if m>=0:
        for a in range(m+1):yield 1,h+a,(-1)**a*comb(m,a)
    elif h>=0:
        for a in range(h+1):yield 0,m+a,(-1)**a*comb(h,a)
    else:
        for a in range(-m):yield 0,m+a,comb(-h+a-1,a)
        for a in range(-h):yield 1,h+a,comb(-m+a-1,a)
@lru_cache(None)
def J(side,p,ell):
    # finite part under common lower cutoff, including constant at zero
    q=p+1
    if side:
        if not q:return -M**(ell+1)/(ell+1)
        w=(1-Z)**q
        if not ell:return (1-w)/q
        return -(w*M+(1-w)/q)/q
    if not q:return -D if ell else L
    if not ell:return Z**q/q
    c=R(1,-q)if q<0 else 0
    return (Z**q*M+c+sum(a*J(i,j,0)for i,j,a in pf(q,-1)))/q
def terms(b,d,P):
    for (i,j,k),v in P.terms():
        i,j,k=map(int,(i,j,k))
        for a in range(j+1):
            c=R(str(v))*comb(j,a)*(-1)**a
            q=a+1-d
            for h,ell,u in ([(0,0,c/q),(q,0,-c/q)]if q else [(0,1,-c)]):
                for side,p,w in pf(i-j-1,h-b):
                    yield (k-i-2,side,p,ell),u*w
def integrate(A,col):
    T=Counter()
    for (c,b,d),P in A.items():
        if c==col:
            for k,w in terms(b,d,P):T[k]+=w
    ans=sum(v*Z**k*J(i,p,l)for (k,i,p,l),v in T.items()if v)
    return sum(s.factor(c)*L**i*M**j*D**k for (i,j,k),c in s.Poly(ans,L,M,D).terms())
def solve():
    data=json.load(gzip.open(root/'results/v17beta.json.gz'))
    A=groupby(data)
    out={c:integrate(A,c)for c in sorted(set(c for c,b,d in A))}
    return out
if __name__=='__main__':
    out=solve()
    for c,y in out.items():print(c,y)
