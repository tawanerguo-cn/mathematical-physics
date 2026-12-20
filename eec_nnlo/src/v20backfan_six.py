"""RR 6b leading m=6 residue, two collinear spectators in a soft-detector configuration."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(910)
import json
from collections import Counter,defaultdict
from functools import lru_cache
from itertools import combinations
from math import prod
from flint import fmpq as Q,fmpq_poly as G
from v20input import getlines,results
from v20backfan_uv import gamma,gcdred,plus,serial
from v20backfan_faces import data

# B=1+a, C=1+a+q, K=D+H, y=1-x.
label='aqDHxyBCK'
m={3:(0,''),5:(0,'q'),9:(-1,'x'),17:(-1,'y'),6:(0,'a'),10:(1,'xD'),18:(1,'yD'),
   12:(-1,'ax'),20:(-1,'ay'),24:(1,'H'),7:(0,'C'),11:(-1,'x'),19:(-1,'y'),13:(-1,'xB'),
   21:(-1,'yB'),14:(-1,'ax'),22:(-1,'ay'),25:(-1,''),26:(1,'K'),28:(-1,'a'),
   15:(-1,'xB'),23:(-1,'yB'),27:(-1,''),29:(-1,'B'),30:(-1,'a')}
def vector(M):
    r,s=m[M]
    return (r,)+tuple(s.count(c)for c in label)
def arms(e):
    for sw in (0,1):
        for root in (2,3,4):
            p=[sw,1-sw,0,0,0];p[root]=2
            z=3
            for j in range(2,5):
                if not p[j]:p[j]=z;z+=1
            def shift(mask):return sum(1<<p[j]for j in range(5) if mask>>j&1)
            ext=list(map(shift,e))
            if not {7,26}<=set(ext):continue
            S=[vector(v)for v in ext]
            edges=[vector((1<<p[i])+(1<<p[j]))for i,j in combinations(range(5),2)]
            v=[0 if p[j]==2 else (1-2*sw) for j in (2,3,4)]+[-1-m[shift(l)][0]for l in sorted(set(e))]
            yield tuple(p),tuple(v),tuple(map(sum,zip(*S))),edges

@lru_cache(None)
def betaform(vec):
    a,q,d,e,x,y,B,C,K=vec
    assert C<0 and K<0
    t=2+d+e+K
    A=a+t;Q=q+t
    X=3-B-C-Q
    num=[(1+x,1),(1+y,1),(1+e,1),(-K-1-e,-1),(t,2),(0,-5),(1-t,4),
         (Q,-3),(-C-Q,3),(A,-3),(X-A,5)]
    den=[(2+x+y,2),(-K,0),(1-t,-1),(1,6),(t,-3),(-C,0),(X,2),(1,1),(1,1)]
    factors=[gamma(*z)for z in num]+[gamma(*z)[::-1]for z in den]
    p,q=(prod(s)for s in zip(*factors))
    return gcdred((p,q*G([2,2])))

def run():
    table=defaultdict(lambda:G([0]))
    matched=[];missing=[];extra=[];ct=Counter()
    for i,((e,rows),(e2,M,V,w,s,a)) in enumerate(zip(getlines('RR'),data('RR'),strict=True)):
        assert e==e2
        ids={tuple(v):j for j,v in enumerate(V)if w[j]>0 and 6*w[j]==s[j] and a[j]<=0}
        for p,v,den,edges in arms(e):
            if v in ids:matched.append([i,p,ids.pop(v)])
            else:missing.append([i,p,v])
            for c,b,z,n,f in rows:
                powers=tuple(map(int,z))
                val=sum(t*r[0]for r,t in zip(edges,powers))-den[0]
                assert val>=-4,(i,p,z,val)
                if val!=-4:continue
                vec=tuple(sum(t*r[j]for r,t in zip(edges,powers))-den[j]for j in range(1,len(den)))
                table[c,vec]+=G([0]*b+[Q(n,f)])
                ct[c]+=1
        extra.extend([i,k,v]for v,k in ids.items())
    print('counts',len(matched),len(extra),len(missing),ct,'bad',extra[:3],missing[:3],flush=True)
    all_=defaultdict(lambda:(G([0]),G([1])))
    for (c,vec),coef in table.items():
        if coef:
            p,q=betaform(vec)
            all_[c]=plus(all_[c],(coef*p,q))
    for c,F in sorted(all_.items()):print(c,F,flush=True)
    out=dict(m=6,n=0,common='exp(-3*EulerGamma*b)*gamma(1+b)*gamma(1-3*b)*gamma(1+3*b)*gamma(1-5*b)*gamma(1+5*b)*gamma(1+4*b)/(gamma(1+2*b)*gamma(1+6*b))',
            matched=matched,missing=missing,extra=extra,terms=ct,rational=[[c,serial(v)]for c,v in sorted(all_.items())])
    (results/'v20backfan_six.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
    return out
if __name__=='__main__':run()
