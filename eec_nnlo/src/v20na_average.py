"""Integrate unmeasured secondary two-body sphere exactly at b=0."""
from v20na_direct import *
from collections import Counter
from fractions import Fraction
from math import comb
X=T.gen(7)
def az(i,j,g):
    # Scaled by t^(i+j) for the C and F factors.
    a=A*t-2*s*u;b=B*t-2*s*v
    M=(A*A*t*t-a*a,(A*B-2*s*D)*t*t-a*b,B*B*t*t-b*b)
    w=a**i*b**j*X**(i+j)
    assert i+j<=3
    for n in range(3):
        if n<=j and 2-n<=i:
            w+=comb(i,2-n)*comb(j,n)*a**(i-2+n)*b**(j-n)*M[n]*X**(i+j-2)*(1-X*X)/2
    return w*(t*X)**g
@lru_cache(None)
def avg(i,j,g,pole):
    w=az(i,j,g)
    o,h=zero,zero
    for m,a in w.terms():
        l=int(m[7]);assert l%2==0
        M=T.from_dict({tuple(map(int,m[:7]))+(0,0,0):a})
        h+=M
        o+=M*(-sum((fmpq(1,2*k+1)for k in range(l//2)),fmpq(0)) if pole else fmpq(1,l+1))
    return tuple(M*t**(5-i-j-2*pole)for M in [o,h if pole else zero])
@lru_cache(None)
def weighted():
    out=defaultdict(lambda:zero)
    test=defaultdict(lambda:zero)
    for d,ab in load().items():
        den=tuple(i for i in d if i not in (12,28))
        factor=s**(2-d.count(12))*(s+t)**(2-d.count(28))
        for p,poly in enumerate(ab):
            for m,a in poly.terms():
                M=T.from_dict({tuple(map(int,m[:7]))+(0,0,0):a})
                mean,end=avg(*map(int,m[7:]),p)
                out[den]+=M*factor*mean
                test[den]+=M*factor*end
    common=Counter()
    for d in out:common|=Counter(d)
    def check(Q):return sum((P*prod(LINES[i]for i in (common-Counter(d)).elements())for d,P in Q.items()),zero)
    assert check(test)==zero
    return dict(out),check(out),list(common.elements())
if __name__=='__main__':
    out,full,den=weighted()
    print('full',len(full),'den',den,'common',full.gcd(s**2*(s+t)**2*t**5*prod(LINES[i]for i in den)))
    for d,m in out.items():print(d,len(m),m.gcd(s**2*(s+t)**2*t**5))
