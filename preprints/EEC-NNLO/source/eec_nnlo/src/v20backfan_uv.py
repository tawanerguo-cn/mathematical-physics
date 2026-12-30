"""Direct UV m=4,n=0 boundary in detector light-cone coordinates."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(910)
from itertools import product,combinations
from collections import defaultdict,Counter
from fractions import Fraction
from math import prod,factorial
import json
from v20input import getlines,results
from flint import fmpq as Q,fmpq_poly as P

def rows(k=2,cut='UV'):
    # tuple components are delta, a, q, D, (1+a), (1+a+q).
    one=(0,)*6
    m={3:one,5:(0,0,1,0,0,0),9:(-1,0,0,0,0,0),6:(0,1,0,0,0,0),
       10:(1,0,0,1,0,0),12:(-1,1,0,0,0,0),7:(0,0,0,0,0,1),11:(-1,0,0,0,0,0),
       13:(-1,0,0,0,1,0),14:(-1,1,0,0,0,0)}
    assert k==2 and cut=='UV'
    for i,(e,terms)in enumerate(getlines('UV')):
        for x,y in product((0,1),repeat=2):
            p=(x,1-x,2+y,3-y)
            def shift(j):return sum(1<<p[a] for a in range(4) if j>>a&1)
            D=[m[shift(j)]for j in e]
            N=[m[(1<<p[u])+(1<<p[v])] for u,v in combinations(range(4),2)]
            for c,t,z,n,d in terms:
                delta,a,q,v,r,s=(sum(int(h)*j[l]for h,j in zip(z,N))-sum(j[l]for j in D)for l in range(6))
                if v>=0 or s>=0:continue
                assert delta>=-3,(i,e,p,z,delta)
                if delta==-3:yield i,(x,y),c,t,(a,q,-v,-r,-s),Fraction(n,d)

def gcdred(PQ):
    p,q=PQ
    if not p:return P([0]),P([1])
    assert q
    h=p.gcd(q)
    p,q=p//h,q//h
    u=q[next(i for i,v in enumerate(q)if v)]
    return p/u,q/u

def gamma(a,c):
    # Γ(a+cb) / Γ(1+cb)
    b=P([0,c]);u=P([1])
    if a<1:return u,prod((b+i for i in range(a,1)),start=u)
    return prod((b+i for i in range(1,a)),start=u),u

def betaform(a,q,d,r,s):
    # (1+cb) shifts cancel except Γ(1−3b)Γ(1+3b)Γ(1−2b).
    t=q+1-d
    x=a+1-d
    u=3+r+s-t
    numerator=[(1-d,1),(0,-3),(d,3),(t,-2),(s-t,2),(x,-2),(u-x,4)]
    denominator=[(1,1),(d,0),(1,4),(1-d,-2),(s,0),(u,2)]
    w=Counter(c for a,c in numerator)-Counter()
    w.subtract(c for a,c in denominator)
    assert +w==Counter({-3:1,3:1,-2:1}) and -w==Counter({0:2})
    factors=[gamma(*k)for k in numerator]+[gamma(*k)[::-1]for k in denominator]
    p,q=(prod(t)for t in zip(*factors))
    return gcdred((p,q*P([2,2])))

def plus(U,V):
    a,b=U;c,d=V
    return gcdred((a*d+b*c,b*d))

def serial(f):
    return [[str(a)for a in p]for p in f]

def run():
    vals=defaultdict(lambda:defaultdict(lambda:P([0])))
    keys=defaultdict(set)
    for i,perm,c,t,u,w in rows():
        vals[i,c][u]+=P([0]*t+[Q(w.numerator,w.denominator)])
        keys[i].add(perm)
    all_=[(P([0]),P([1]))for c in range(3)]
    per=[]
    for (i,c),m in sorted(vals.items()):
        a,b=P([0]),P([1])
        for key,F in m.items():
            if F:
                p,q=betaform(*key)
                a,b=plus((a,b),(F*p,q))
        all_[c]=plus(all_[c],(a,b))
        if a:per.append([i,c,serial((a,b))])
    print('legs',len(keys),sum(map(len,keys.values())),dict(keys),flush=True)
    print('all',all_,flush=True)
    table=dict(common='exp(-2*EulerGamma*b)*gamma(1-3*b)*gamma(1+3*b)*gamma(1-2*b)',
        uv_basis=['FF','FA','Ff'],m=4,n=0,orientations={i:sorted(keys[i])for i in sorted(keys)},
        rational=[serial(f)for f in all_],family_rational=per)
    (results/'v20backfan_uvfour.json').write_text(json.dumps(table,indent=1)+'\n',encoding='utf8')
    return table
if __name__=='__main__':run()
