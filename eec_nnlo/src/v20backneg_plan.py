"""Endpoint regions of the negative-twist balanced 4-body face."""
from v20rfseven_guard import install,usage
if __name__=='__main__':install(865)
from v20backm1rv_core import MASK,INDEX,POWERS,RATES,masks
from v20input import getlines,edges,colors,results,save_lines
from collections import Counter,defaultdict
from functools import cache,lru_cache
from itertools import combinations,product,islice
from flint import fmpz_mat as Mat,fmpq as Q,fmpq_poly as P
import json,gzip,sys,time
import numpy as np
FLIP=((0,1,2,3),(0,1,3,2),(1,0,3,2),(1,0,2,3))
def move(m,a):
    return sum(1<<a[i] for i in range(4) if m&(1<<i))
@cache
def shift(s):
    a=FLIP[s]
    seq=[move(i,a)for i in MASK]
    return [seq.index(i)for i in MASK]
SLOTS=(0,1,4)
def deg(m):return tuple(int(k in INDEX[m])for k in SLOTS)
D=np.array([deg(m)for m in MASK],dtype=np.int16)
def plus(*a):return tuple(map(sum,zip(*a)))
def eps(n,i):return tuple(int(k==i)for k in range(n))
def rank(a):return int(Mat([list(i)for i in a]).rank())
@cache
def chord(M):
    return tuple((i,j,M[i]^M[j],deg(M[i]^M[j]))for i,j in combinations(range(len(M)),2)if(M[i]^M[j]).bit_count()>=2)
@cache
def vertices(M,h):
    N=len(M);C=chord(M)
    v=[]
    for U in product(range(3),repeat=N):
        if min(U)or any(U[i]+U[j]+2*d[h]<2 for i,j,f,d in C):continue
        A=[eps(N,i)for i,t in enumerate(U)if t==0]
        B=[plus(eps(N,i),eps(N,j))for i,j,f,d in C if U[i]+U[j]+2*d[h]==2]
        if rank(A+B)==N:v.append(U)
    return v
@cache
def regions(M,u):
    N=len(M);C=chord(M)
    on=tuple(int(h!=u)for h in range(3))
    out=[]
    for U0 in product(*[vertices(M,h)if h!=u else [(0,)*N]for h in range(3)]):
        Z=tuple(zip(*U0))
        S=tuple(i for i,t in enumerate(Z)if not any(t))
        F=tuple((i,j,f)for i,j,f,d in C if all(Z[i][h]+Z[j][h]+2*d[h]==2 for h in range(3)if h!=u))
        if not S or not F:continue
        A=[eps(N,i)+(0,)for i in S]+[plus(eps(N,i),eps(N,j))+(1,)for i,j,f in F]
        if rank(A)<N+1:continue
        assert all(t in (0,2) for q in Z for t in q)
        U=tuple(tuple(t//2 for t in q)for q in Z)
        out.append((U,S,F))
    return tuple(out)
def plans(ext,M):
    for u,Z in ((2,(0,)),(1,range(4)),(3,range(2))):
        for orientation in Z:
            a=FLIP[orientation]
            e=tuple(move(q,a)for q in ext)
            H=tuple(move(q,a)for q in M)
            p=plus(*(deg(k)for k in e),(0,0,0))
            for U,S,F in regions(H,u):
                r=tuple(t+len(M)-3-s if h!=u else 0 for h,(t,s)in enumerate(zip(p,plus(*U))))
                if min(r)<0:continue
                yield u,orientation,e,H,U,S,F,r
def labels(u,F):
    def label(m):
        if u==3:return (0,0)
        if u==2:return tuple(int(k in INDEX[m])for k in (4,5))
        return (int(1 in INDEX[m]),int(3 in INDEX[m]or m==11))
    return tuple((i,j,*label(m))for i,j,m in F)
def inspect():
    counts=Counter()
    for i,(e,M,R)in enumerate(getlines('RV')):
        for u,o,ext,H,U,S,F,r in plans(e,M):
            counts[(u,len(H),S,labels(u,F))]+=1
    print(len(counts),sum(counts.values()),Counter(u for u,*a in counts),flush=True)
    for k,n in sorted(counts.items()):print(k,n)
def path(lo,hi,high=False):return results/f'v20backneg_sel{5 if high else ""}_{lo}_{hi}.jsonl.gz'
def collect(lo=0,hi=1016,high=False):
    import v20kernel as ker
    # A single application of the dimension term of the Laplacian consumes
    # one power of E[0], hence no term with d+E[0]<5 can contribute here.
    old=ker.raw_loop
    @cache
    def short(src):
        raw=old(src)
        def filt(t):
            q,d,h,E=ker.unpack(t)
            return d+E[0]>=5
        return dict(raw,rows=[(c,e,M,[t for t in W if filt(t)])for c,e,M,W in raw['rows']])
    start=time.monotonic();cnt=Counter();st=Counter()
    def gen():
        for i,(e,M,T)in enumerate(getlines('RV')):
            if not lo<=i<hi:continue
            pl=list(plans(e,M))
            if not pl:continue
            f=object.__new__(ker.Family)
            f.e=e;f.M=M;f.rows=T
            for c in sorted({p[-1]for p in T}):
                src=(t for t in f.loop_terms(c)if (t[1]>=5)==high)
                while True:
                    B=list(islice(src,8192))
                    if not B:break
                    cnt['total']+=len(B)
                    ex=np.array([r[2]for r in B],dtype=np.int16)
                    nu=np.array([r[3]for r in B],dtype=np.int16)
                    lap=(np.array([r[4]for r in B],dtype=np.int16)-nu.sum(1))//2
                    for j,(u,o,ext,H,U,S,F,r)in enumerate(pl):
                        z=ex[:,shift(o)]
                        d=np.array(r)-z@D-nu@np.array(U)-lap[:,None]
                        if u!=3:d[:,u]=0
                        J=np.flatnonzero((d>=0).all(axis=1))
                        if not len(J):continue
                        cnt[u]+=len(J)
                        Y=[]
                        for k in J:
                            v=tuple(map(int,d[k]));st[u,v]+=1
                            Y.append([v,int(lap[k]),list(map(int,z[k])),B[k][3],B[k][1],str(B[k][5])])
                        yield [i,j,c,Y]
            if i%75==0:print(i,round(time.monotonic()-start),dict(cnt),usage(),flush=True)
    p=path(lo,hi,high)
    part=p.with_suffix('.part')
    try:
        if high:ker.raw_loop=short
        save_lines(part,gen())
    finally:ker.raw_loop=old
    part.replace(p)
    print('full',cnt,st,round(time.monotonic()-start),usage(),flush=True)
def records(lo=0,hi=1016,high=False):
    book=[tuple(plans(e,M))for e,M,T in getlines('RV')]
    with gzip.open(path(lo,hi,high),'rt',encoding='utf8')as fp:
        for line in fp:
            i,j,c,Y=json.loads(line)
            yield i,c,book[i][j],Y
if __name__=='__main__':
    if sys.argv[1:]==['info']:inspect()
    elif sys.argv[1:]==['high']:collect(high=True)
    else:collect(*map(int,sys.argv[1:]))

