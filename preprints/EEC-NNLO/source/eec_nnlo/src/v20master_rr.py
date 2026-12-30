"""M0 and M1 before Laurent expansion for the unmodified RR 1+4 table."""
import json,gzip,time
from collections import defaultdict
from functools import lru_cache
from itertools import combinations,permutations,product
from math import prod
from flint import acb as C, arb as R, ctx, fmpq as Q, fmpq_mpoly_ctx as Ring
from v20master import root
from v18frobenius import integrals
from v20input import colors

def read():
    with gzip.open(root/'results/v20_RR.jsonl.gz','rt',encoding='utf8') as fp:
        for i,row in enumerate(fp):
            e,T=json.loads(row)
            if max(e)==15 and e.count(15)==2:
                yield i,tuple(e),T

def kind(e):
    if set(e)<={3,5,9,12,13,15}:return 'v20cl'
    if not set(e)&{7,11}:return 'mass13'
    return 'other34'

legs=tuple(combinations(range(4),2))
indices=tuple(tuple(combinations(range(5),2)).index(pair) for pair in legs)
masks=tuple(2**i+2**j for i,j in legs)
choices=[]
for a,b,i,j in permutations(range(4)):
    idx=tuple(legs.index(tuple(sorted((x,y)))) for x,y in
              [(a,i),(b,i),(a,j),(b,j),(i,j),(a,b)])
    choices.append((idx,i,j))

@lru_cache(None)
def canonical(power,triple):
    best=None
    for idx,i,j in choices:
        if triple[i]+triple[j]!=sum(triple):continue
        y=tuple(power[u] for u in idx)+(-triple[j],-triple[i])
        a,b,c,d,E,F,g,k=y
        rating=(min(a,b)<0 and min(c,d)<0,E<0,max(0,-E),sum(abs(z)for z in y[:4]),y)
        if best is None or rating<best:best=rating
    return best[-1]

def collect(groups):
    ring=Ring.get(tuple('s'+str(i) for i in range(6)))
    zero=ring.constant(0)
    S=ring.gens()
    def edge(i,j):
        return zero if i==j else S[legs.index(tuple(sorted((i,j))))]
    X=[sum(edge(i,j) for j in range(4)) for i in range(4)]
    poly=[[X[0]*X[1]*X[i],X[1]*edge(i,0)+X[0]*edge(i,1),S[0]*X[i]] for i in range(4)]
    sums=defaultdict(Q)
    for idx,e,T in groups:
        powers=tuple(e.count(u) for u in masks)
        triple=tuple(e.count(15-2**a) for a in range(4))
        co=defaultdict(lambda:defaultdict(Q))
        for c,k,m,n,d in T:
            m=tuple(map(int,m))
            [i]=[a for a,p in enumerate((3,6,8,9)) for _ in range(m[p])]
            co[c,k,i][tuple(m[p] for p in indices)]+=Q(n,d)
        extra=defaultdict(lambda:zero)
        for (c,k,i),L in co.items():
            A=ring.from_dict(dict(L))
            for j,y in enumerate(poly[i]):
                extra[c,k,j]+=A*y
        for (c,k,j),P in extra.items():
            for m,v in P.terms():
                U=canonical(tuple(int(w)-d for w,d in zip(m,powers)),triple)
                assert max(U[-2:])>=-1
                assert not(min(U[:2])<0 and min(U[2:4])<0 and min(U[:4])<-1)
                sums[idx,c,k,j,U]+=v
    return {k:v for k,v in sums.items() if v}

def mass(h,m,n):
    """M^(m-3) (1-M)^n on the normalized five-body phase space."""
    def rising(a,j):
        if j>=0:return prod(a+i for i in range(j))
        return 1/prod(a-i for i in range(1,1-j))
    return rising(3*h,m-3)*rising(2*h,n)/rising(5*h,m+n-3)

def factors(h):
    mu=2*h+1
    x=mass(h,2,1)
    y=mass(h,1,2)
    t=mass(h,0,3)
    return (x/4+y*(1+1/mu)/4+t*(1+3/mu)/16,
            -y/(4*mu)-t/(8*mu),-t/(8*mu),mass(h,1,1)/4)

def evaluate(table,b,N,only=None):
    h=1+b
    normal=((-3*R.const_euler()*b).exp()*h.gamma()**4*(2*h).gamma()
            /(h*(5*h).gamma()*(4*h).gamma()))
    f=factors(h)
    if only is not None:
        table={key:x for key,x in table.items() if key[0] in only}
    values=integrals(h,sorted({key[-1] for key in table}),N)
    out=defaultdict(lambda:[C(0),C(0)])
    coef={}
    for (idx,c,k,j,U),w in table.items():
        if k not in coef:coef[k]=normal*b**k
        a=w*coef[k]*values[U]
        cell=out[idx,colors[c]]
        cell[0]+=a*f[j]
        if j==2:cell[1]+=a*f[3]
    return out

if __name__=='__main__':
    st=time.monotonic()
    groups=list(read())
    print(len(groups),{k:sum(kind(e)==k for i,e,T in groups) for k in ('mass13','other34','v20cl')})
    A=collect(groups)
    print(len(A),len({k[-1] for k in A}),time.monotonic()-st)
    ctx.prec=210
    V=evaluate(A,C('0.021'),72)
    print(len(V),time.monotonic()-st)
    print(next(iter(V.items())))
