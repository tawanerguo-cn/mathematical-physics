"""Exact pure-z completion and double tangential seeds of the W system."""
from collections import Counter,defaultdict
from functools import lru_cache
from pathlib import Path
from hashlib import sha256
from flint import fmpq as Q,fmpq_mat as Mat
import json,gzip
from v20fourw_gauss import get,parse,root,de,t,z,Rat,logd,der,variable
RES=root/'results'
MATFILE=RES/'v20backpole_matrix.json.gz'
GAUSS=RES/'v20fourw_gauss.json.gz'

def pure(poly):
    C=Counter()
    for f,n in poly.factor()[1]:
        if not f.degrees()[1]:
            a=variable(f)
            assert a in ('z','z - 1'),a
            C[a]+=int(n)
    return C
def pure_ratio(x):
    q=x.reduce()
    c=pure(q.num).copy()
    c.subtract(pure(q.den))
    return c
@lru_cache(None)
def complete(j):
    data=get(j)
    names=data['names'];letters=data['letters']
    phase=de.v*{0:de.g,5:de.m,1:de.A}[j]
    M=defaultdict(dict);U=defaultdict(dict)
    for out,v in ((M,data['angular']),(U,data['base'])):
        for i,n,f,u in v:out[i,n][f]=Q(u)
    old=de.axis
    de.axis=2
    try:
        table=de.table(2 if j==1 else 1)
        R={}
        for (i,u)in enumerate(names):
            for (l,v)in enumerate(names):
                a=table[u].get(v,Rat(0))
                if i==l:a+=logd(phase)
                for s,q0 in M[i,l].items():
                    h=parse(s);a+=q0*der(h)/(t-h)
                for s,q0 in U[i,l].items():a-=q0*logd(parse(s))
                a=a.reduce()
                if not a:continue
                p=(a*z*(z-1)).reduce()
                assert p.den.is_constant()and p.num.degrees()[2]<=1 and not any(p.num.degrees()[:2])
                q=sum((b for m,b in p.num.terms()if not m[2]),Q(0))
                r=sum((b for m,b in p.num.terms()),Q(0))
                assert not (a+q/z-r/(z-1)).reduce()
                if q:R[i,l,'z']=-q
                if r:R[i,l,'z - 1']=r
    finally:de.axis=old
    c=defaultdict(Q);h=len(names)
    for u,a in enumerate(letters):
        for (i,l,f),v in R.items():c[u*h+i,u*h+l,f]+=v
        for w,b in enumerate(letters):
            if a==b:continue
            d=pure_ratio(parse(a)-parse(b))
            for i,l,s,v in data['angular']:
                if s==b:
                    for p,y in d.items():
                        c[u*h+i,u*h+l,p]+=Q(v)*y
                        c[u*h+i,w*h+l,p]-=Q(v)*y
    return [[i,l,p,str(y)]for (i,l,p),y in sorted(c.items())if y]
def save_matrix():
    r={str(j):complete(j)for j in (0,1,5)}
    r['gauss_sha256']=sha256(GAUSS.read_bytes()).hexdigest()
    MATFILE.write_bytes(gzip.compress(json.dumps(r,separators=(',',':')).encode(),mtime=0))
@lru_cache(None)
def matrix(j):
    if MATFILE.exists():
        data=json.loads(gzip.decompress(MATFILE.read_bytes()))
        assert data['gauss_sha256']==sha256(GAUSS.read_bytes()).hexdigest()
        extra=data[str(j)]
    else:extra=complete(j)
    return get(j)['matrix']+extra

from itertools import product,combinations_with_replacement
from v20fourw_period import endpoint_inverse
from v20vseries_uvred import reduce,TARGET
from v20vseries_half import plus,mul,scale
from v20vseries_uv import FULL_BASIS
from v20backuv import BASIS
from v20backuv_chart import coords
SEEDFILE=RES/'v20backpole_seed.json.gz'
def corner(a,tag,rev):
    n,d,z0,_=coords[tag]
    if rev:n,d=d-n,d-n*z0
    def sub(f):
        m=int(f.degrees()[1])
        h=sum((n**p[1]*d**(m-p[1])*z0**p[2]*q for p,q in f.terms()))
        return m,h
    k,u=sub(a.num);l,v=sub(a.den)
    def aux(g):return min((tuple(p),Q(q))for p,q in g.terms())
    ((i,s),x)=aux(u*d**l);((p,h),y)=aux(v*d**k)
    return i-p,s-h,x/y
@lru_cache(None)
def chart(tag,rev):
    roots=[]
    for a in get(0)['letters'][:8]:
        i,s,c=corner(parse(a)-1,tag,rev)
        assert c==1
        roots.append((i,s))
    groups=sorted({r for r in roots if r>(0,0)})
    # Negative numbers denote infinity or the constant root 2.
    return [groups.index(r)+1 if r in groups else -1 if r==(0,0)else -2
            for r in roots]+[0,len(groups)+1]

@lru_cache(None)
def scaled(w):
    # x from 0 to infinity, z=x/(1+x). 0 -> 0-1, -1 -> -1 (coefficient).
    return {a:Q((-1)**sum(a))for a in product(*[((1,)if i else (0,1))for i in w])}
@lru_cache(None)
def connection(tag,rev,w):
    # t from 0 to 1. On reversing in x=1-t, the smallest scales are last
    # in the reversed GPL. Keep the static letter 2 in the original t chart.
    h=chart(tag,rev)
    r=[h[a]for a in w[::-1]]
    if -2 in r:return {}
    v={}
    for ix in combinations_with_replacement(range(h[9]),len(w)):
        if any(i>max(a,0)for i,a in zip(ix,r)):continue
        static=tuple((2 if a==-1 else int(a!=0))for i,a in zip(ix,r)if not i)[::-1]
        x={static:Q(1)}
        for j in range(1,h[9]):
            x=mul(x,scaled(tuple(int(a==j)for i,a in zip(ix,r)if i==j)))
        plus(v,x,(-1)**(len(w)-len(static)))
    return v
def prod(a,b):
    v=[{}for i in range(4)]
    for i,u in enumerate(a):
        for j,w in enumerate(b[:4-i]):
            if u and w:plus(v[i+j],mul(u,w))
    return v
def add(a,b,c=1):
    return [plus(u.copy(),v,c)for u,v in zip(a,b)]
def times(a,c):return [scale(v,c)for v in a]
def rational(p):
    return [{():Q(p[i])}if i<len(p)and p[i]else {} for i in range(4)]
def gamma_ratio(indices):
    t=rational([1])
    for i in (2,3):t[i]=scale(TARGET[i-1],Q((-1)**i*sum(c*k**i for k,c in indices),i))
    return t
def beta(tag,j,rev):
    r=(2 if j==1 else 1)
    def limits(p):return corner(p,tag,rev)
    A=de.X-de.q
    for p in [z,1-z,de.X,de.Y,de.q,1-de.q,A]:
        assert limits(p)[2]==1
    N=gamma_ratio([(2,1),(r,1),(1,-1),(r+1,-1)])
    U=prod(N,rational([1,2]))
    S=lambda n:prod(rational([1,2]),gamma_ratio([(2,1),(n,1),(-n,1),(1-n,-1),(1+n,-1)]))
    def hyper(a):
        i,l,c=limits(a)
        if (i,l)<(0,0):return rational([])
        near=(i,l)==(0,0)
        if near:
            i,l,d=limits(a-1)
            assert c==d==1 and(i,l)>(0,0)
        else:assert c==-1
        v=rational([])
        for n in range(3):
            for w in product(range(2),repeat=n):
                t=w+(1,)
                plus(v[n+1],{t:Q(1)}if near else scaled(t),(-1-r)**w.count(0))
        return prod(U,v)
    u=[None,times(U,Q(1,r)),times(U,-1)]+[hyper(a)for a in
        (-de.q/A,-de.Y/A,de.X/A,1+de.Y/A,-de.q/(1-de.q),1/(1-de.q))]
    v={f'U{i}':a for i,a in enumerate(u) if i}
    a=add(u[1],S(r),Q(r-1,r))
    v['Y6_0']=a;v['Y6_1']=times(S(r),Q(r+1,r))
    for i in (2,3,6):v[f'Y6_{i}']=add(u[i],a,-1)
    v['Y10_0']=U;v['Y10_2']=times(S(1),-2)
    for i in (1,4,5):v[f'Y10_{i}']=add(u[i],u[2],-1)
    for i,q,sgn,J in [(7,7,1,(1,2,3,4)),(11,8,-1,(1,2,5,6))]:
        v[f'Y{i}_0']=times(u[q],sgn)
        for k in J:v[f'Y{i}_{k}']=add(u[k],u[q],-1)
    return [[v[name][h]for name in get(j)['names']]for h in range(4)]
@lru_cache(None)
def red(w):
    return {BASIS.index(FULL_BASIS[i]):Q(str(c))for i,c in reduce({w:1}).items()}
def simplify(x):
    u={}
    for w,q in x.items():plus(u,red(w),q)
    return u
def empty():return [{}for _ in range(26)]
def push(a,x):
    y=empty()
    for i,l,c in a:plus(y[i],x[l],c)
    return y
def dense(a):
    return [(i,l,a[i,l])for i in range(26)for l in range(26)if a[i,l]]
@lru_cache(None)
def links(j):
    D=get(j);M=[[]for _ in range(10)]
    for i,l,a,q in D['angular']:M[D['letters'].index(a)].append((i,l,Q(q)))
    U,E=endpoint_inverse(D,'1')
    return M,dense(endpoint_inverse(D,'0')[0]),dense(U),dense(E)
def cross(out,v,g,c=1):
    for t,x in zip(out,v):
        if x:plus(t,mul(g,x),c)
def derive(tag,j,rev=False):
    B=beta(tag,j,rev)
    M,U,V,E=links(j)
    A=[empty()for _ in range(4)]
    P=[[empty()for _ in range(10)]for _ in range(4)]
    # Invert the t-transport order by order, using the known beta_1.
    for n in range(4):
        for x,y in zip(A[n],B[n]):plus(x,y)
        assert not any(map(simplify,push(E,B[n])))
        for x,y in zip(P[n][8],push(U,A[n])):plus(x,y)
        for x,y in zip(P[n][9],push(V,B[n])):plus(x,y,-1)
        def walk(m,w,v):
            if m==3:return
            for i in range(10):
                u=(i,)+w
                q=connection(tag,rev,u)
                if q:cross(P[m+1][i],v,q)
                if m+1<3 or q:
                    t=push(M[i],v)
                    if q:cross(A[m+1],t,q,-1)
                    if any(t):walk(m+1,u,t)
        walk(n,(),A[n])
    out={}
    for n in range(4):
        check=empty()
        for i in range(10):
            for x,y in zip(check,push(M[i],P[n][i])):plus(x,y)
            for l,y in enumerate(P[n][i]):
                for s,q in simplify(y).items():out[n,26*i+l,s]=q
        assert not any(map(simplify,check)),(n,list(map(simplify,check)))
    return out
def save_seed():
    v={}
    for tag,j,rev in product('BLH',(0,1,5),range(2)):
        y=derive(tag,j,rev)
        print(tag,j,rev,len(y),Counter(i for n,k,i in y),flush=True)
        v[f'{tag}{j}{rev}']=[[*h,str(x)]for h,x in sorted(y.items())]
    v['gauss_sha256']=sha256(GAUSS.read_bytes()).hexdigest()
    SEEDFILE.write_bytes(gzip.compress(json.dumps(v,separators=(',',':')).encode(),mtime=0))
@lru_cache(None)
def seed(tag,j,rev=False):
    if not SEEDFILE.exists():return derive(tag,j,rev)
    r=json.loads(gzip.decompress(SEEDFILE.read_bytes()))
    assert r['gauss_sha256']==sha256(GAUSS.read_bytes()).hexdigest()
    return {(n,k,i):Q(t)for n,k,i,t in r[f'{tag}{j}{int(rev)}']}
if __name__=='__main__':
    from v20rfseven_guard import install
    install(930)
    save_matrix();save_seed()

