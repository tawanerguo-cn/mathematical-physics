"""Exact (e,r) charts for the six-edge W insertion. Every orientation uses its own Jacobian."""
from v20rfseven_guard import install,usage
if __name__=='__main__':install(930)
from v20backuv_chart import src,P,Q,U,coords,leading,defaultdict,Counter,lru_cache,R,e,r,one
from v20backuv_source import ROOT,exact,D
from v20fourw_gauss import get
from math import prod
import sys,json,gzip
from hashlib import sha256
from time import monotonic
J=(0,5,1)
COLORS=('FFF','FFA','FAA','FFf','FAf','S')
MIN={'B':-1,'H':-5,'L':-3}
Q0={'B':U**28*(U-1)**5*(U-2),'L':U**11*(U**2+1)**6*(U**2-1)**6,'H':U**33*(U-1)**5}
WORK=ROOT/'build/v20backuv_w'
def denom(c,n):return Q0[c]*D[c]**(n-MIN[c])
def coordinate(c,rev):
    a,d,z,j=coords[c]
    if not rev:return a,d,z,j
    a,d,j=d-a,d-z*a,(1-z)*j
    if c=='L':a,d,j=a//e,d//e,j//e**2
    return a,d,z,j
@lru_cache(None)
def powers(c,rev):
    a,d,z,j=coordinate(c,rev)
    return [[p**h for h in range(68)]for p in (a,d,z)]
@lru_cache(2048)
def kterm(c,rev,l,m):
    assert 0<=l<=m<68
    a,d,_=powers(c,rev)
    return a[l]*d[m-l]
def poly(c,rev,terms,m=0,jac=False):
    t=defaultdict(lambda:R.constant(0));pows=powers(c,rev)[2]
    for l,k,v in terms:t[l]+=pows[k]*v
    f=sum((kterm(c,rev,l,m)*u for l,u in t.items()),R.constant(0))
    if jac:f*=coordinate(c,rev)[-1]
    return f
@lru_cache(None)
def pull(c,rev,t):
    p=src.parse(t).num
    d=int(p.degrees()[1])
    v=[(int(x[1]),int(x[2]),w)for x,w in p.terms()]
    return leading(poly(c,rev,v,d)),leading(coordinate(c,rev)[1]**d)
@lru_cache(1)
def raw():
    return [json.loads(gzip.decompress((ROOT/f'results/v20fourw_t{i}.json.gz').read_bytes()))for i in range(6)]
def weights(c,rev,j,B=3):
    @lru_cache(512)
    def den(d,m):return leading(poly(c,rev,d,m))
    for col,t in enumerate(raw()):
        for i,p,q in t[str(j)]:
            d=tuple((l,k,Q(v))for (u,l,k,b),v in q)
            assert all(u==b==0 for (u,l,k,b),v in q)
            terms=defaultdict(list)
            for (_,l,k,b),v in p:
                if b<=B:terms[b].append((l,k,Q(v)))
            if not terms:continue
            m=max(max(l for l,k,v in d),max(l for u in terms.values()for l,k,v in u)+2)
            for b,w in terms.items():
                yield col,b,i,leading(poly(c,rev,w,m-2,True)),den(d,m)
def inspect(c,rev):
    print(c,rev,coordinate(c,rev))
    for t in sorted({p for i,l,p,w in get(1)['matrix']}|{'z','z - 1'}):
        (j,p),(k,q)=pull(c,rev,t)
        print(t,j-k,p[0],q[0])
    for j in J:
        V=Counter();A=Counter()
        for col,b,i,(l,p),(k,q)in weights(c,rev,j):
            V[l-k]+=1
            for t,m in q[0].factor()[1]:A[str(t)]=max(A[str(t)],m)
        print(c,rev,j,V,A,usage(),flush=True)
def prepare(c,rev,j,B=3,nmax=0):
    N=(2 if c=='L'else 1)*nmax-MIN[c]
    ds=[D[c]**a for a in range(N+1)]
    out=[]
    for col,b,i,(l,p),(k,q)in weights(c,rev,j,B):
        m=l-k-MIN[c]
        assert m>=0
        if m>N:continue
        h=exact(Q0[c],q[0])
        t=[exact(v*ds[r],q[0])for r,v in enumerate(q[:N-m+1])]
        A=[]
        for s in range(N-m+1):
            y=p[s]*h*ds[m+s]if s<len(p)else P()
            for a in range(1,min(s+1,len(t))):
                if t[a]:y-=t[a]*A[s-a]
            A.append(y)
        out.append((col,b,i,m,A))
    return out
@lru_cache(None)
def rational_sources():
    files=[ROOT/f'results/v20fourw_t{i}.json.gz'for i in range(6)]
    return {p.name:sha256(p.read_bytes()).hexdigest()for p in files}
def get_weights(c,rev,j,B=3,nmax=0,reset=False):
    WORK.mkdir(parents=True,exist_ok=True)
    name=WORK/f'R{c}{int(rev)}_{j}_{B}_{nmax}.gz'
    if not reset and name.exists():
        d=json.loads(gzip.decompress(name.read_bytes()))
        if isinstance(d,dict)and d.get('sources')==rational_sources():
            return [(a,b,i,m,[P([Q(v)for v in p])for p in A])for a,b,i,m,A in d['rows']]
    t=prepare(c,rev,j,B,nmax)
    d=[[a,b,i,m,[list(map(str,p.coeffs()))for p in A]]for a,b,i,m,A in t]
    payload=dict(sources=rational_sources(),rows=d)
    name.write_bytes(gzip.compress(json.dumps(payload,separators=(',',':')).encode(),mtime=0))
    return t
if __name__=='__main__':
    if '--inspect'in sys.argv:
        for c in ('B','L','H'):
            for rev in (False,True):inspect(c,rev)
    else:
        st=monotonic()
        for c in ('B','L','H'):
            for rev in (False,True):
                for j in J:
                    u=get_weights(c,rev,j,reset=True)
                    print(c,rev,j,len(u),round(monotonic()-st,2),usage(),flush=True)
