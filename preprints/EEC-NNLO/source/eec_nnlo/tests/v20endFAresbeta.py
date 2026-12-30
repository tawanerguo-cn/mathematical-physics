"""Independent Euler beta check of the Gram descendants' r=0 contact."""
from functools import lru_cache
from math import prod
import json
import sympy as sy
from v20endFAmixW import records
from v20endFAcollect import read,vector,b,results

@lru_cache(None)
def shift(n,a):
    # Gamma(n+a*b) / Gamma(1+a*b)
    p=prod((j+a*b for j in range(min(1,n),max(1,n))),start=sy.S.One)
    return p if n>0 else 1/p

@lru_cache(None)
def reduced(u,v,n):
    # R^u S^v / (1+R)^n (1+R+S)^5 times the b powers.
    betaS=shift(v+1,2)*shift(4-v,6)/shift(5,8)
    betaR=shift(u+1,4)*shift(n+3-u-v,4)/shift(n+4-v,8)
    return sy.cancel(betaS*betaR)

def beta(c,kind):
    value=0
    count=0
    for j,x,d,q,J in records(c,kind):
        assert 13 not in J and 15 not in J
        if d[4]!=-1 or x[2]-sum(d)+1:continue
        e=d[0]+d[2]
        u,v,n=x[1]+2+e,x[3],1+e+J.count(7)
        value+=sy.Rational(str(q))*b**j*(-1)**(e%2)*reduced(u,v,n)
        count+=1
    rat=sy.factor(4*value/((1+b)*b**3))
    # Separate the gamma series to avoid symbolic gamma expansions at poles.
    gamma=[sy.S.One]
    for k in range(1,7):
        gamma.append(sy.expand(sum(sy.Integer(-1)**i*sy.zeta(i)*
            (sum(t**i for t in (-1,-2,2,6,4,4))-2*8**i)*gamma[k-i]
            for i in range(2,k+1))/sy.Integer(k)))
    P,Q=(p.expand()for p in sy.fraction(sy.cancel(b**5*rat)))
    assert Q.coeff(b,0)
    expected=[]
    for k in range(7):
        expected.append(sy.expand((sum(gamma[i]*P.coeff(b,k-i) for i in range(k+1))-
            sum(expected[i]*Q.coeff(b,k-i)for i in range(k)))/Q.coeff(b,0)))
    ref=read(f'v20endFAmixW_{c}.json')['parts'][kind]
    assert count==ref['records']
    assert all(not sy.expand(expected[i+5]-v) for i,v in vector(ref).items())
    print(c,kind,count,rat,flush=True)
    return dict(records=count,rational=str(rat))

def verify():
    values={c:{k:beta(c,k)for k in ('j7','gram')}for c in range(3)}
    out=dict(scope='x2 -> 0 in the two 7,13 Gram descendants, before Gram denominators',
             gamma='exp(-3*EulerGamma*b)*prod(Gamma(1+t*b),t=-1,-2,2,6,4,4)/Gamma(1+8*b)^2',
             checked=list(range(-5,2)),values=values)
    (results/'v20endFAresbeta.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':verify()
