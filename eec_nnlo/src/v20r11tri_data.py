"""Project the homogeneous degree -1 triangle inputs to degree -2 on each measured edge."""
from v20rmv_scalar import get,measure,Poly,Q,results,inc,Pij
from collections import defaultdict,Counter
import gzip,json
from pathlib import Path
CHAINS=((0,1,7),(0,3,7),(0,1,7,15),(0,3,7,15))
COLORS=('FFF','FFA','FAA','FFf','FAf','S')
cache=results.parent/'build'/'v20r11tri'


def select():
    T=defaultdict(Poly)
    counts=Counter()
    for c,M,r,key,q in get(chains=CHAINS):
        counts[c,M,r]+=1
        for det,pair in enumerate(Pij):
            for K,v in ([(key,q)] if r else measure(det,key,q)):
                m,k,W,Z,d,nu,eta=K
                assert sum(m)-k-d==-1
                assert sum(W)-sum(Z)-sum(eta)-len(eta) in (0,1-r)
                Y=inc(inc(W,pair[0]),pair[1])
                m=inc(m,det,-1)
                j=det
                if M[1]==1:
                    m,Y,Z,nu=m[::-1],Y[::-1],Z[::-1],nu[::-1]
                    j=2-j
                T[c,M,j,m,Y,Z,d,nu,eta]+=v
    cache.mkdir(exist_ok=True,parents=True)
    with gzip.open(cache/'input.gz','wt',encoding='utf8')as f:
        for k,q in T.items():
            if q:f.write(json.dumps([*k,[str(v)for v in q.coeffs()]])+'\n')
    (cache/'counts.json').write_text(json.dumps([[c,M,r,n]for (c,M,r),n in counts.items()]),encoding='utf8')
    print(sum(counts.values()),len(T),sum(bool(p)for p in T.values()),flush=True)


def read():
    if not (cache/'input.gz').exists():select()
    with gzip.open(cache/'input.gz','rt',encoding='utf8')as f:
        for line in f:
            c,M,j,m,Y,Z,d,nu,eta,p=json.loads(line)
            yield c,tuple(M),j,tuple(m),tuple(Y),tuple(Z),d,tuple(nu),tuple(eta),Poly([Q(k)for k in p])


if __name__=='__main__':
    select()
    H=Counter();P=Counter();R=Counter();K=Counter()
    for c,M,j,m,Y,Z,d,nu,eta,p in read():
        if M==(0,3,7,15):H[d,nu,eta]+=1
        a,q,f=m
        if Z[0] and q<0 or Z[1] and f<0:P[Z,q,f,j]+=1
        R[q,f]+=1;K[c]+=1
    print('loop037',sorted(H));print('conflict',sum(P.values()),sorted(P))
    print('qf',sorted(R));print('rows',K)
