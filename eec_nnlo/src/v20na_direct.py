"""Exact charge-even FAf five-body tree in secondary pair variables.

Each record stores two polynomials divided by a monomial in the mass
invariants. For the second polynomial divide additionally by t^2-G^2.
"""
from functools import lru_cache
from collections import defaultdict,Counter
from math import prod
from pathlib import Path
from flint import fmpq_mpoly_ctx,fmpq
import json,gzip,time
import cdrq5 as c
NAMES=('D','A','B','s','t','u','v','C','F','G')
T=fmpq_mpoly_ctx.get(NAMES)
D,A,B,s,t,u,v,C,F,G=T.gens()
one=T.constant(1)
zero=T.constant(0)
VAR=(D,(A+C)/2,(A-C)/2,u,(B+F)/2,(B-F)/2,v,s,(t+G)/2,(t-G)/2)
LINES={12:s,13:A+s,14:B+s,17:u,18:v,20:(t+G)/2,24:(t-G)/2,28:s+t,29:s+t+A+u,30:s+t+B+v}
DEN=(12,13,14,17,18,28,29,30)
ROOT=Path(__file__).resolve().parents[1]
TABLE=ROOT/'data/v20na_direct.json.gz'
@lru_cache(None)
def mon(m):
    if not any(m):return one
    j=next(i for i,k in enumerate(m)if k)
    w=list(m);w[j]-=1
    return VAR[j]*mon(tuple(w))
def generate():
    data=defaultdict(lambda:zero)
    for d,p,l,w in c.blocks():
        if l==1:data[d]+=sum((mon(tuple(map(int,m)))*a for m,a in w.terms()),zero)*fmpq(int(4**p),128)
    merged=defaultdict(lambda:zero)
    for d,P in data.items():
        d=list(d)
        for j in (20,24):
            if not j in d:P*=LINES[j]
            else:d.remove(j)
        assert not set(d)-set(DEN)
        merged[tuple(d)]+=4*P
    rows={}
    for d,P in merged.items():
        a,b=zero,zero
        for m,h in P.terms():
            j=int(m[9])
            assert (int(m[7]+m[8])+j)%2==0
            M=prod(x**int(y)for x,y in zip(T.gens()[:9],m[:9]))*h
            b+=M*t**(j//2*2)*G**(j%2)
            a-=sum((M*t**(2*i)*G**(j-2-2*i)for i in range(j//2)),zero)
        assert P==a*(t*t-G*G)+b
        if a or b:rows[d]=(a,b)
    return rows

def serialize(P):
    return [[*map(int,m),int(a.numerator),int(a.denominator)]for m,a in P.terms()]
def write(rows):
    raw=[[list(d),serialize(a),serialize(b)]for d,(a,b)in sorted(rows.items())]
    TABLE.write_bytes(gzip.compress(json.dumps(raw,separators=(',',':')).encode(),mtime=0))
@lru_cache(None)
def load():
    def decode(v):return T.from_dict({tuple(m):fmpq(n,d)for *m,n,d in v})
    return {tuple(d):(decode(a),decode(b))for d,a,b in json.loads(gzip.decompress(TABLE.read_bytes()))}
def direct(S):
    D,c,d,u,e,f,v,s,p,q=S
    A=c+d;B=e+f;t=p+q
    Y=(D,A,B,s,t,u,v,c-d,e-f,p-q)
    lines={k:L(*Y)for k,L in LINES.items()}
    return sum((a(*Y)+b(*Y)/(4*p*q))/prod(lines[i]for i in d)for d,(a,b)in load().items())
if __name__=='__main__':
    start=time.time();R=generate()
    print('seconds',time.time()-start,'rows',len(R),'sizes',sum(len(a)for a,b in R.values()),sum(len(b)for a,b in R.values()))
    for i in [0,1]:
        print(i,Counter(tuple(map(int,m[7:]))for rr in R.values()for m,_ in rr[i].terms()))
    write(R)
    for e in range(3):
        S=[fmpq((j*7+e*5)%17+1,13)for j in range(10)]
        actual=direct(S);want=c.numeric(S)[1]
        print(actual==want,float(want));assert actual==want
