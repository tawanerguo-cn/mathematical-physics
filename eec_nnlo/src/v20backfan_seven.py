"""Leading n=0 m=7 branch of RR. Project all 178 primitive rays in physical variables."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(910)
from v20input import results,getlines
from v20backfan_uv import gamma,gcdred,plus,serial
from itertools import combinations
from collections import Counter,defaultdict
from functools import lru_cache
from flint import fmpq as Q,fmpq_poly as P
import json
from math import prod

# a,A=1+a,t=q/A,D,U,X,H=|sqrt(U)e-sqrt(X)n|², B=1+t,C=1+U,E=t+U,F=1+t+U,G=1+H.
label='aAtDUXHBCEFG'
m={3:(0,''),5:(-1,''),9:(0,'At'),17:(0,'U'),6:(1,'D'),10:(0,'a'),18:(2,'DX'),
   12:(-1,'a'),20:(1,'DH'),24:(0,'aU'),7:(-1,''),11:(0,'AB'),19:(0,'C'),13:(-1,'A'),
   21:(-1,''),14:(-1,'a'),22:(1,'DG'),25:(0,'AE'),26:(0,'aC'),28:(-1,'a'),
   15:(-1,'A'),23:(-1,''),27:(0,'AF'),29:(-1,'A'),30:(-1,'a')}
def vector(M):
    j,s=m[M];return (j,)+tuple(s.count(c)for c in label)
def rows():
    ids=defaultdict(list)
    for M,N,H,L,ex,arms in json.loads((results/'v20backfan_patterns_RR.json').read_text()):
        if M==7 and N==0:
            for i,j,p in arms:ids[i].append((j,p))
    for i,(e,R)in enumerate(getlines('RR')):
        for j,p in ids[i]:
            def shift(v):return sum(1<<p.index(k)for k in range(5)if v>>k&1)
            den=list(map(sum,zip(*(vector(shift(l))for l in e))))
            edges=[vector(shift((1<<u)+(1<<v)))for u,v in combinations(range(5),2)]
            for c,k,z,n,f in R:
                powers=tuple(map(int,z))
                delta=sum(t*r[0]for r,t in zip(edges,powers))-den[0]
                assert delta>=-5,(i,j,e,delta)
                if delta!=-5:continue
                vec=tuple(sum(t*r[u]for r,t in zip(edges,powers))-den[u]for u in range(1,len(den)))
                yield c,k,vec,Q(n,f)

@lru_cache(None)
def integ(a,A,d):
    k=2+d
    x=2+a+d;y=1-d-A
    num=[(k,2),(0,-6),(1-k,5),(x,-4),(y-x,6)]
    den=[(1-k,-1),(1,7),(k,-4),(y,2)]
    factors=[gamma(*z)for z in num]+[gamma(*z)[::-1]for z in den]
    return gcdred(tuple(prod(s)for s in zip(*factors)))

def run():
    tab=defaultdict(lambda:P([0]))
    for c,k,v,f in rows():tab[c,v]+=P([0]*k+[f])
    print('total',len(tab),flush=True)
    Z=defaultdict(lambda:(P([0]),P([1])))
    ct=Counter()
    for (c,v),F in tab.items():
        a,A,t,d,U,X,H,B,C,E,L,G=v
        if not F:continue
        if X>=0 and H+G>=0 and G>=0:continue
        if X<0 and H>=0 and G>=0:continue
        if B>=0 and E>=0 and L>=0:continue
        key=c,t+d,U,X,H,B,C,E,L,G
        p,q=integ(a,A,d)
        Z[key]=plus(Z[key],(p*F,q))
    out=[]
    for k,pq in sorted(Z.items()):
        if pq[0]:out.append([k,serial(pq)]);ct[k[0],k[3],k[4],k[-1]]+=1
    print('after',len(out),ct,flush=True)
    print(*(f'{v[0]}'for v in out[:10]),sep='\n')
    (results/'v20backfan_seven.json').write_text(json.dumps(out,separators=(',',':'))+'\n',encoding='utf8')
    return out
if __name__=='__main__':run()
