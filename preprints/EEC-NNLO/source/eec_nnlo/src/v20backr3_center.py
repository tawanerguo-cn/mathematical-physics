"""Isolate the simultaneous v2,v3 -> 0 pole between the two T orientations."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(930)
from v20backr3_source import *
from v20backfan_faces import setup,Faces
from itertools import combinations,combinations_with_replacement
from functools import cache
from v20input import save_lines
import gzip,json
from math import prod,factorial as fac

@lru_cache(None)
def centers():
    raw=read(results/'v20backfan_raw_RV.json.gz')
    out=defaultdict(list)
    for i,rr in plan().items():
        e,M,V,w,s,l=raw[i]
        cols={a[4]:r for r,a in enumerate(rr)if a[3]}
        if len(cols)!=2:continue
        r=cols[1]
        _,j,lo,T,sw,A,X,E,order,ip=rr[r]
        _,j2,lo2,*rest=rr[cols[0]]
        assert V[j][:2]==[0,0]and V[j2][:2]==[2,2]
        C=Faces(np.array(V,dtype=np.int64),setup('RV',e,M)[0])
        ok=C.degree((1<<j)+(1<<j2))==2
        C.closure.cache_clear()
        if not ok:continue
        H=A+X
        v=V[j2][-len(M):]
        u=tuple(int(v[k]==1)+2*int(t>=len(A))for t,k in enumerate(order))
        assert 0 in u
        A0=tuple(t for t,q in enumerate(u)if not q)
        opts=[]
        for a in A0:
            for flip in (0,1):
                def mask(m):return (m&3)|((m&4)<<1)|((m&8)>>1)if flip else m
                g=tuple(mask(t^H[a])for t in H)
                assert all((t&1)*2+((t&2)>>1)==q for t,q in zip(g,u))
                perm=tuple(sorted(range(len(H)),key=lambda i:(u[i],g[i])))
                opts.append((tuple(g[t]for t in perm),tuple(sorted(mask(t)for t in E)),perm,flip))
        G,E0,per,flip=min(opts)
        out[G].append((i,r,lo,lo2,E0,per,flip))
    return sorted(out.items())

def uid(t):return (t&1)*2+((t&2)>>1)
def shifts(G):return tuple(uid(t)for t in G)
def browse():
    print(len(centers()),sum(map(lambda x:len(x[1]),centers())))
    for j,(G,T)in enumerate(centers()):
        print(j,G,shifts(G),len(T),min(z[2]for z in T),min(z[3]for z in T))

def selected(index):
    G,T=centers()[index]
    C=shifts(G)
    for i,r,lo,lo2,E,per,flip in T:
        row,terms=read(path(i))['rows'][r]
        J=tuple(E.count(t)for t in (5,9,6,10,12,7,11,13,14))
        for c,n,k,m0,x,y,d,e,f,*v in terms:
            if flip:x,y,d,e=y,x,e,d
            if n>0:continue
            A=tuple(v[a]for a in per)
            k0=k+sum(b+1 for q,b in zip(C,A)if q&2)
            k2=k0-sum(b+1 for q,b in zip(C,A)if q&1)
            x-=J[0];y-=J[1];d-=J[2];e-=J[3];f-=J[4]
            m=1+x+y+f-J[7]-k2
            assert n==1+d+e+f-J[8]-k and m>=lo2
            if m>0:continue
            yield (c,n,m,k0,(x,y,d,e,f,*(-t for t in J[5:])),A),P(list(map(Q,v[-1])))

def collect(index):
    T=defaultdict(P)
    for key,p in selected(index):T[key]+=p
    return {k:p for k,p in T.items()if p}

def addv(x,y):return tuple(a+b for a,b in zip(x,y))
@cache
def edits(G):
    # powers of lambda,rho,k,z,D,E,f,P=(D/z+E),S=(1+z),alpha.
    def item(i=0,j=0,k=0,z=0,d=0,e=0,f=0,p=0,s=0,a=-1,c=-1):
        return (i,j,k,z,d,e,f,p,s,*(int(r==a)+int(r==c)for r in range(len(G))))
    tree=((item(j=1,z=1),item(i=1,z=-1,d=1)),
          (item(j=1),item(i=1,e=1)),
          (item(i=1,f=1,s=-1),),(item(j=1,f=1,p=-1),))
    sigma=(item(j=1,s=1),item(i=1,p=1),item(i=1,j=1,f=1))
    C=shifts(G)
    H=tuple(item(q>>1,q&1,a=i)for i,q in enumerate(C)if q)
    F=[]
    for a,c in combinations(range(len(G)),2):
        for t,i,j,z,d,e,f in ((3,0,0,0,0,0,0),(5,0,1,1,0,0,0),(9,0,1,0,0,0,0),
                              (6,1,0,-1,1,0,0),(10,1,0,0,0,1,0),(12,1,1,0,0,0,1)):
            if (G[a]^G[c])&t!=t:continue
            x=i+(C[a]>>1)+(C[c]>>1)-1
            y=j+(C[a]&1)+(C[c]&1)-1
            assert x>=0 and y>=0
            if x or y:F.append(item(x,y,1,z,d,e,f,a=a,c=c))
    return item(),(*tree,sigma,H,tuple(F))

@lru_cache(800)
def terms(V,p,b0,F,m,j):
    out=[]
    if not V or not (p or b0 or F):return ()
    a=P([1])
    for n in range(1,m+j+1):
        a*=P([-1])if F else P([p+1-n,b0])
        if not a:break
        for I in combinations_with_replacement(range(len(V)),n):
            x=sum(V[i][0]for i in I);y=sum(V[i][1]for i in I)
            if x>m or y>j:continue
            v=tuple(map(sum,zip(*(V[i]for i in I))))
            q=a/prod(fac(k)for k in Counter(I).values())
            out.append((v,q))
    return tuple(out)

@lru_cache(90)
def jet(G,n,m,j,h,e):
    O,T=edits(G)
    if not (m or j):return ((O[2:],P([1])),)
    A={O:P([1])}
    for s,(V,p)in enumerate(zip(T,(*e,n-3,h,0))):
        L=terms(V,p,-2 if 4<=s<=5 else 0,s==6,m,j)
        if not L:continue
        B=A.copy()
        for v,q in L:
            for u,r in A.items():
                if v[0]+u[0]>m or v[1]+u[1]>j:continue
                k=addv(v,u)
                if k in B:B[k]+=q*r
                else:B[k]=q*r
        A=B
    return tuple((u[2:],v)for u,v in A.items()if u[:2]==(m,j)and v)

def makegroup(G,T,c,n):
    A=defaultdict(P)
    for (col,i,j,k,v,a),p in T.items():
        if col!=c or i>n or j>n:continue
        x,y,d,e,f,*u=v
        b=(k,x-d,d,e,f,u[3],u[2],*a)
        for t,q in jet(G,n,n-i,n-j,2*k-len(G)-sum(a),tuple(u)):
            A[addv(b,t)]+=p*q
    for (k,z,d,e,f,r,s,*a),p in A.items():
        if p:yield (c,n,k,z,d,e,f,r,s,tuple(a)),p

def centpath(index):return results/'v20backr3_center'/f'{index:02}.jsonl.gz'
def expanded(index):
    fp=centpath(index)
    if fp.exists():
        with gzip.open(fp,'rt',encoding='utf8')as f:
            for line in f:
                *k,a,b=json.loads(line)
                yield (*k,tuple(a)),P(list(map(Q,b)))
        return
    G=centers()[index][0]
    T=collect(index)
    for c in sorted(set(t[0]for t in T)):
        for n in range(min(max(t[1],t[2])for t in T),1):
            yield from makegroup(G,T,c,n)
def store(indices):
    ti=time.perf_counter()
    for i in indices:
        f=centpath(i)
        if f.exists():continue
        f.parent.mkdir(exist_ok=True)
        h=Counter()
        def output():
            for k,q in expanded(i):
                h[k[1]]+=1
                yield [*k,list(map(str,q.coeffs()))]
        part=f.with_suffix('.part')
        save_lines(part,output());part.replace(f)
        jet.cache_clear();terms.cache_clear()
        print(i,centers()[i][0],h,round(time.perf_counter()-ti,1),round(usage()[1]),flush=True)

def stats():
    H=Counter()
    for i,(G,T)in enumerate(centers()):
        S=collect(i)
        R=Counter((t[1],t[2])for t in S)
        H.update(R)
        print(i,G,len(S),sorted(R.items()),round(usage()[1]),flush=True)
    print(H)
if __name__=='__main__':
    if 'stats' in sys.argv:stats()
    elif 'run' in sys.argv:store(list(map(int,sys.argv[2:]))or range(len(centers())))
    else:browse()
