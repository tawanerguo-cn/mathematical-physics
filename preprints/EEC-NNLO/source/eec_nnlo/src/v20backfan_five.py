"""Common scaling faces of the RR m=5 n=0 branch."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(910)
from collections import Counter,defaultdict
from itertools import combinations
import json,numpy as np
from functools import lru_cache
from math import prod
from flint import fmpq as Q,fmpq_poly as P
from v20input import results,getlines
from v20backfan_faces import data,Faces
from v20backfan_raw import setup
from v20backfan_uv import gamma,gcdred,plus,serial

def pairs():
    db=data('RR')
    T=defaultdict(dict)
    for m,n,h,z,ex,arms in json.loads((results/'v20backfan_patterns_RR.json').read_text()):
        if m!=5:continue
        if h[1]!=-1:
            for i,j,p in arms:
                masks=[sum(1<<p.index(l)for l in range(5)if g>>l&1)for g in db[i][0]]
                assert 18 not in masks and {20,25}<=set(masks)
            continue
        for i,l,p in arms:T[i][l]=int(h[2]!=-1),p
    out=defaultdict(list)
    for i,R in T.items():
        e,M,V,w,s,a=db[i]
        if len(R)<2:continue
        F=Faces(np.array(V),setup('RR',e,M)[0])
        for j,k in combinations(R,2):
            if F.degree((1<<j)+(1<<k))!=2:continue
            (m,u),(n,v)=R[j],R[k]
            if m>n:m,n,u,v=n,m,v,u
            if m==0:
                assert n==1 and u[0]==v[0] and u.index(v[2]) in (2,3)
                p=[u[0],u[1],v[2],u[5-u.index(v[2])],u[4]]
                tag='CB'
            else:
                assert u[0]!=v[0]
                if u[2]==v[2]:
                    assert [x+y for x,y in zip(V[j],V[k])]==[0]*3+[-2]*(len(V[j])-3)
                    p=u
                    tag='same'
                else:
                    p=[u[0],u[1],u[2],v[2],9-u[2]-v[2]]
                    tag='BB'
            out[i].append((j,k,tag,p))
        F.closure.cache_clear()
    return out

labels='deaqABC'
def geom(tag):
    # k=2 is the hardest u leg. In CB the third leg has u3=1/sigma.
    # In BB v3=1/sigma, u3=sigma*e. A=1+a, B=1+q, C=1+a+q.
    CB=tag=='CB'
    u2=(-1,-1)if CB else (-1,0)
    u3=(0,-1)if CB else (0,1)
    neg=lambda ab:(-ab[0],-ab[1])
    z=(0,0)
    ed={3:(z,''),5:(u2,''),9:(u3,'' if CB else 'e'),17:(z,'q'),
         6:(neg(u2),'d'),10:(neg(u3),'e' if CB else ''),18:(z,'a'),
         12:(((u2[0]-u3[0]),u2[1]-u3[1]),'e' if CB else ''),
         20:(u2,'a'),24:((0,-1),'a' if CB else 'q')}
    weights={}
    for M in range(3,32):
        if M.bit_count()<2:continue
        S=[v for k,v in ed.items()if k&M==k]
        val=tuple(min(e[l]for e,d in S)for l in (0,1))
        terms=tuple(sorted(w for y,w in S if y==val))
        if len(terms)!=1:
            t={('','a'):'A',('','q'):'B',('','a','q'):'C'}[terms]
        else:t=terms[0]
        weights[M]=val+tuple(t.count(c)for c in labels)
    return weights

def contract():
    rows=pairs()
    Z=defaultdict(lambda:P([0]));count=Counter();extra=Counter()
    for i,(ext,ins)in enumerate(getlines('RR')):
        for j,k,tag,p in rows[i]:
            count[tag]+=1
            if tag=='same':continue
            w=geom(tag)
            def shift(x):return sum(1<<p.index(r)for r in range(5)if x>>r&1)
            ds=[shift(m) for m in ext]
            den=list(map(sum,zip(*(w[m]for m in ds))))
            e=[w[shift((1<<a)+(1<<b))]for a,b in combinations(range(5),2)]
            for c,t,z,n,f in ins:
                powers=tuple(map(int,z))
                val=tuple(sum(t*a[r]for t,a in zip(powers,e))-d for r,d in enumerate(den))
                assert min(val[:2])>=-3,(i,ext,p,z,val)
                if val[:2]!=(-3,-3):continue
                d,h,a,q,A,B,C=val[2:]
                if d>=0 or h>=0:continue
                if tag=='CB':A-=3
                if C==0 and (not A or not B):continue
                key=(tag,c,d,h,a,q,A,B,C)
                Z[key]+=P([0]*t+[Q(n,f)])
                extra[tag,c]+=1
    print('common',count,'terms',extra,'keys',len(Z),flush=True)
    print(Counter((k[0],k[-3:])for k in Z),flush=True)
    return rows,Z

def betaform(d,e,a,q,A,B,C):
    x=2+d+e+a;y=2+d+e+q
    num=[(1+d,1),(1+e,1),(0,-4),(-1-d-e,3)]
    den=[(1,1),(-d,0),(-e,0),(1,5),(2+d+e,-2)]
    if C==-1:
        if A==0:x,y,A,B=y,x,B,A
        assert B==0 and A<0
        num.extend([(y,-2),(1-y,2),(x,-2),(1-A-y-x,4)])
        den.extend([(1,0),(1-A-y,2)])
        typ='one'
    else:
        assert C==0 and A==B==-1
        num.extend([(x,-2),(1-x,2),(y,-2),(1-y,2)])
        typ='two'
    f=[gamma(*z)for z in num]+[gamma(*z)[::-1]for z in den]
    p,q=(prod(s)for s in zip(*f))
    return typ,gcdred((p,q*P([2,2])))

def run():
    rows,Z=contract()
    direct=defaultdict(lambda:(P([0]),P([1])))
    per=defaultdict(lambda:(P([0]),P([1])))
    for (tag,c,*v),coef in Z.items():
        if not coef:continue
        typ,(p,q)=betaform(*v)
        direct[c,typ]=plus(direct[c,typ],(p*coef,q))
        per[c,typ,tag]=plus(per[c,typ,tag],(p*coef,q))
    for key,val in sorted(direct.items()):print(key,val,flush=True)
    obj=dict(m=5,n=0,order=2,convention='coefficient of -log(xi), xi=(1-z)/z in z^3 E',
             common='exp(-3*EulerGamma*b)*gamma(1+b)*gamma(1-4*b)*gamma(1+3*b)*gamma(1-2*b)/gamma(1+5*b)',
             one='gamma(1+4*b)',two='gamma(1+2*b)^2',
             rational=[[*k,serial(v)]for k,v in sorted(direct.items())],
             separate=[[*k,serial(v)]for k,v in sorted(per.items())],
             pairs=rows)
    (results/'v20backfan_five.json').write_text(json.dumps(obj,indent=1)+'\n',encoding='utf8')
    return obj
if __name__=='__main__':run()
