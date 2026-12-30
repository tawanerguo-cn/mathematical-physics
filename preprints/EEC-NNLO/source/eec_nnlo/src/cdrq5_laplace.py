"""Independent inclusive J=1 integrals from a Lorentz-cone Laplace transform."""
from itertools import combinations,permutations,product
from functools import lru_cache
from collections import Counter,defaultdict
from math import prod,comb
import sympy as sp
from cdrq5 import PAIRS,blocks,ROOT,F,poly
from cdr_phase import Projection
import json

h=sp.Symbol('h')
d=2*h+1
def rf(t,n):return prod((t+j for j in range(n)),start=sp.Integer(1))
MAPS=tuple(tuple(PAIRS.index(tuple(sorted((p[i],p[j])))) for i,j in PAIRS) for p in permutations(range(5)))
@lru_cache(None)
def orbit(m):
    return min(tuple(m[i] for i in order) for order in MAPS)
def neighbor_pairs(items):
    if not items:
        yield ();return
    for j in range(1,len(items)):
        for rest in neighbor_pairs(items[1:j]+items[j+1:]):
            yield ((items[0],items[j]),)+rest
@lru_cache(None)
def tensor(edges):
    """Average of products of ordinary Euclidean direction cosines."""
    if not edges:return sp.Integer(1)
    cnt=Counter(i for e in edges for i in e)
    if any(n%2 for n in cnt.values()):return 0
    v=min(cnt,key=cnt.get)
    neighbors=tuple(sum(t)-v for t in edges if v in t)
    rest=tuple(t for t in edges if v not in t)
    val=sp.Integer(0)
    for pairs in neighbor_pairs(neighbors):
        new=tuple(tuple(sorted(e)) for e in pairs if e[0]!=e[1])
        val+=tensor(tuple(sorted(rest+new)))
    return val/prod(d+i for i in range(0,cnt[v],2))

@lru_cache(None)
def scalar(m):
    k=sum(m)
    degrees=[0]*5
    for (i,j),v in zip(PAIRS,m):
        degrees[i]+=v;degrees[j]+=v
    val=sp.Integer(0)
    for p in product(*(range(v+1) for v in m)):
        edges=tuple(e for e,n in zip(PAIRS,p) for _ in range(n))
        val+=(-1)**sum(p)*prod(comb(u,v) for u,v in zip(m,p))*tensor(edges)
    return sp.factor(val*prod(rf(2*h,t) for t in degrees)/(2**k*rf(5*h,k)*rf(4*h,k)))

def formula():
    # J=1, hence all six inverse propagators replaced by 1.
    sums=defaultdict(int)
    for den,p,i,P in blocks():
        for m,x in P.to_dict().items():
            assert x.q==1 and sum(m)==4
            sums[i,orbit(tuple(map(int,m))),p]+=int(x)
    vals=[0,0]
    for (i,m,p),x in sums.items():
        vals[i]+=scalar(m)*x*(2*h+2)**p/128
    return [sp.factor(v) for v in vals]

def convert(x):
    u,v=x.as_numer_denom()
    return F(int(u),int(v))
def pack(v):
    n,q=v.as_numer_denom()
    terms=lambda x:list(map(int,sp.Poly(x,h).all_coeffs()[::-1]))
    return dict(formula=str(v),p=terms(n),q=terms(q))
def check():
    vals=formula()
    for t in vals:print(t,flush=True)
    assert scalar(tuple([0]*10))==1
    assert scalar(tuple([1]+[0]*9))==sp.Rational(1,10)
    data={'h':'(D-2)/2','factor':'divide by unit phase volume, includes spin /32, omit extra norm()',
          'order':'p and q integer coefficients in h, ascending',
          'values':dict(zip(['FFf','FAf'],map(pack,vals))),'tests':{}}
    for a,b in [(3,4),(1,1),(5,4),(3,2),(2,1),(3,1),(9,2),(13,1),(25,3)]:
        t=sp.Rational(a,b)
        D=2+2*convert(t)
        P=Projection(D)
        direct=[convert(v.subs(h,t)) for v in vals]
        y=[P.inclusive(z) for z in poly(D,1)]
        assert direct==y
        data['tests'][str(t)]=list(map(str,y))
        print(t,*(str(v) for v in direct),flush=True)
    (ROOT/'results/cdrq5_laplace.json').write_text(json.dumps(data,indent=1)+'\n')
if __name__=='__main__':check()
