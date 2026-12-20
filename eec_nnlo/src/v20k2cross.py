"""Five-body splitting tensors -> noninteger sphere moments -> energy sectors.

Only the v9 five-body tensor archive and its polynomial reader feed this
construction. v20k2.json is used at the final comparison, not in reduction.
"""
from collections import defaultdict
from functools import lru_cache
from itertools import permutations
from math import comb,factorial
from pathlib import Path
import json
import sympy as sp
from flint import fmpq_mpoly_ctx, fmpq
from v9factor import read

ROOT = Path(__file__).resolve().parents[1]
COLS = ('qFF','qFA','qFf','gAA','gAf','gFf')
SOURCES = ('FFF','FFA','FFf','FAA','FAf','FFf')
R = fmpq_mpoly_ctx.get(('x','y','b'))
x,y,b = R.gens()
r = 1-x-y
q = x+y
v = 1-y
S = fmpq_mpoly_ctx.get(('s','t','b'))
s,t,B = S.gens()
D = 1+s+s*t
Z = R.constant(0)

@lru_cache(None)
def sphere(j,k):
    """b (1-b)_j (1+b)_k / (1+j+k)! times the angular 2F1."""
    a,u,g = sp.symbols('a u g')
    if k>=0:
        val = sum(sp.rf(2*a-j,i)*sp.rf(-k,i)*u**i/(sp.factorial(i)*sp.rf(1+a,i)) for i in range(k+1))
    else:
        assert j>=0 and k in (-1,-2)
        val = g
        for i in range(j):
            w = 2*a-i
            val = 1+(w-1)/(w-1-a)*((1-u)*val-1)
        if k==-2:
            val = ((1-u+(2*a-j)*u-a)*val+a)/(1-u)
    p = sp.cancel(a*sp.rf(1-a,j)*sp.rf(1+a,k)*val/factorial(1+j+k))
    return [(i,n,m,fmpq(str(c))) for (i,n,m),c in sp.Poly(p,g,u,a).terms()]

def as_xy(poly):
    return poly.compose(Z,Z,Z,Z,Z,x,y,Z,Z,Z,-b)

def reduce_one(num,den):
    """Set the three edges a+l+m=1; keep a measured. Fold x<->y as needed."""
    n = max(sum(int(i) for i in row[2:5]) for row,c in num.terms())//3
    d = den.subs({2:1,3:1,4:1})/9
    assert d*den.context().gen(2)**n*den.context().gen(3)**n*den.context().gen(4)**n*(
        sum(den.context().gens()[2:5]))**2==den
    d = as_xy(d)
    assert d==d.compose(y,x,b)
    raw = defaultdict(dict)
    for row,c in num.terms():
        row = tuple(map(int,row))
        assert not any(row[:2]+row[7:10])
        p = tuple(i-n for i in row[2:5])
        assert sum(p)==0
        raw[p][row[5],row[6],row[10]] = c*(-1)**row[10]
    star = R.constant(0)
    moments = defaultdict(lambda:R.constant(0))
    for (j,k,l),cs in raw.items():
        a = R.from_dict(cs)
        if k<0 and l<0:
            assert (j,k,l)==(2,-1,-1)
            star += a
            for i in (0,1):
                moments[i,-1] -= a+a.compose(y,x,b)
            continue
        if l<0:
            a = a.compose(y,x,b)
            k,l = l,k
        for i in range(l+1):
            for u in range(l-i+1):
                # m=1-a-l. Terms with 1/Gamma(2+j+k)=0 drop out.
                if j+k+i+u>=-1:
                    moments[j+i,k+u] += a*((-1)**(i+u)*comb(l,i)*comb(l-i,u))
    V = [R.constant(0),R.constant(0)]
    for (j,k),coeff in moments.items():
        if not coeff:
            continue
        for i,n,m,c in sphere(j,k):
            assert i in (0,1)
            V[i] += c*coeff*(y*r)**n*q**(4+j-n)*v**(4+k-n)*b**m
    rows = [(star*x*y,d*r)]+[(p*x*y,d*q**4*v**4) for p in V]
    result = []
    for p,a in rows:
        g = p.gcd(a)
        result.append((p/g,a/g))
    return result

@lru_cache(1)
def rows():
    raw = json.loads((ROOT/'results/v9factor.json').read_text(encoding='utf-8'))
    return [reduce_one(*map(read,raw[key][col[0].upper()])) for col,key in zip(COLS,SOURCES,strict=True)]

def homogeneous(poly,X,Y):
    # Remove the common (1+s+st)^-n analytically.
    d = max(int(i+j) for (i,j,l),c in poly.terms())
    ans = S.constant(0)
    for (i,j,l),c in poly.terms():
        ans += c*X**int(i)*Y**int(j)*D**(d-int(i+j))*B**int(l)
    return d,ans

def emit(poly,den,X,Y):
    if not poly:
        return None
    m,p = homogeneous(poly,X,Y)
    n,a = homogeneous(den,X,Y)
    # Jacobian s/D^3. t^(-1+rho b) moments computed in the quadrature.
    p *= s*t*D**max(0,n-m-3)
    a *= D**max(0,3+m-n)
    g = p.gcd(a)
    p,a = p/g,a/g
    assert a.subs({0:0,1:0,2:0})!=0
    # The only uncancelled b-denominator is the gluon spin average 1/(1+b).
    spin = int(a.degrees()[2])
    assert spin in (0,1)
    a = a/(1+B)**spin
    factors = [D,1+s,1+t,1+s*t]
    counts = []
    for f in factors:
        j = 0
        while not a%f:
            a = a/f
            j += 1
        counts.append(j)
    assert a.is_constant()
    terms = [(int(i),int(j),int(k),int(v.p),int(v.q)) for (i,j,k),v in (p/a).terms()]
    return [spin,*counts,terms]

def sector_data():
    result = []
    for order in permutations(range(3)):
        xyr = [None]*3
        for i,vv in zip(order,[S.constant(1),s,s*t]):
            xyr[i]=vv
        data = [[emit(p,d,*xyr[:2]) for p,d in item] for item in rows()]
        result.append((order,data))
    return result

def export():
    table = sector_data()
    path = ROOT/'results/v20k2cross_sectors.txt'
    with path.open('wt',encoding='utf-8') as dst:
        for order,rows0 in table:
            print(*order,file=dst)
            for row in rows0:
                for item in row:
                    if not item:
                        print('0 0 0 0 0 0',file=dst)
                        continue
                    *aux,terms = item
                    print(*aux,len(terms),file=dst)
                    for v in terms:
                        print(*v,file=dst)
    return path

if __name__=='__main__':
    print([(k,[(len(p),str(d.factor())) for p,d in row]) for k,row in zip(COLS,rows())])
    print(export())
