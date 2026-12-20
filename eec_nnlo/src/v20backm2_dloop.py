"""Taylor expansion through NLP and integration of the hard projective loop vertices."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(880)
from v20backm2_dsource import *
from functools import cache

@cache
def sigma(n,m):
    """Coefficient of order m, powers of h=b*delta kept separately."""
    T={(0,zero):Q(1)}
    U={(d,vsub(h,lead[15])):Q(c)for d,h,c in inc(15)}
    V=defaultdict(P)
    f=[P([1])]
    for j in range(m+1):
        for (d,h),w in T.items():
            if d!=m:continue
            for g,x in enumerate(f):V[h,g]+=x*w
        T=mul(T,U,m)
        p=P([n-3-j,-2])
        f=[(x*p+y)/Q(j+1)for x,y in zip(f+[P()],[P()]+f)]
    return [(*key,p)for key,p in V.items()if p]

@cache
def correction(A,X,m):
    M=A+X
    U=[];V=[]
    t=tuple(0 for i in M)
    for i,j in combinations(range(len(M)),2):
        d=int(i>=len(A))+int(j>=len(A))-1
        if d<0:continue
        g=M[i]^M[j]
        mu=tuple(int(q==i or q==j)for q in range(len(M)))
        if d>0 and g in lead and g not in (6,9):U.append((d,lead[g],mu,1))
        for l,h,c in inc(g):U.append((l+d,h,mu,c))
    for i in range(len(A),len(M)):
        V.append((1,zero,tuple(int(q==i)for q in range(len(M))),1))
    def step(C,U,x):
        out=defaultdict(Q)
        for (d,h,u),c in C.items():
            for r,y,v,b in U:
                if d+r<=m:out[d+r,vadd(h,y),vadd(u,v)]+=c*(x*b)
        return out
    C={(0,zero,t):Q(1)};yield_h=[]
    for j in range(m+1):
        B=C
        for l in range(m-j+1):
            for (d,h,u),c in B.items():
                if c and d==m:yield_h.append((j,l,h,u,c))
            B=step(B,V,Q(1))
        C=step(C,U,Q(-1,j+1))
    return yield_h

@cache
def choose(z,l):
    return prod((P([z-i,-2])for i in range(l)),start=P([1]))/Q(fac(l))

@lru_cache(4096)
def loop(A,X,k,mu,m):
    z=2*(k+len(X)+sum(mu[len(A):]))-len(mu)-sum(mu)
    out=defaultdict(P)
    for j,l,h,u,c in correction(A,X,m):
        w=vadd(mu,u)
        K=k+j-sum(u[len(A):])
        p=choose(z,l)*c
        L=R=0;Y=Z=0
        for g,f in zip(X,w[len(A):]):
            e=f+1
            p*=fac(f)
            if g in (1,8,9):L+=e
            elif g in (7,14,15):R+=e
            else:raise ValueError(g)
            if g in (8,14):Y+=e
            if g in (9,15):Z+=e
        shift=vadd(h,(K,-Y,-K,0,-L-R,-Z))
        a=w[0]+1-K;d=w[len(A)-1]+1-K
        if len(A)==2:
            a-=R;d-=L;L=R=0;f=0
        else:f=w[1]+1
        out[K,a,f,d,L,R,shift]+=p
    return [(*key,p)for key,p in out.items()if p]

def jets(ix):
    (sw,A,X),rm=geometry()[ix]
    for col,n0,k,mu,v,w in records(ix):
        for n in range(n0,1):
            for m in range(n-n0+1):
                for K,a,f,d,L,R,h,p in loop(A,X,k,mu,m):
                    t=vadd(h,v)
                    if not sw and t[3]>=0:continue
                    y=w*p
                    for hv,r,u in sigma(n,n-n0-m):
                        h1=vadd(t,hv)
                        if not sw and h1[3]>=0:continue
                        yield (col,n,r,K,a,f,d,L,R,*h1),y*u

def jetfile(ix):return dest(f'jet_{ix}.jsonl.gz')
def loadjets(ix):
    with gzip.open(jetfile(ix),'rt',encoding='utf8')as stream:
        for line in stream:
            *key,w=json.loads(line)
            yield tuple(key),P(list(map(Q,w)))
def run(lo=0,hi=100):
    now=time.perf_counter()
    for ix,((sw,A,X),rm)in enumerate(geometry()):
        if not lo<=ix<hi or jetfile(ix).exists()or not raw(ix).exists():continue
        D=defaultdict(P);ct=0
        for key,w in jets(ix):
            D[key]+=w;ct+=1
        save_lines(jetfile(ix),([*k,list(map(str,w.coeffs()))]for k,w in D.items()if w))
        print(ix,ct,Counter(k[1]for k,w in D.items()if w),round(usage()[1]),round(time.perf_counter()-now,2),flush=True)
        del D
if __name__=='__main__':run(*map(int,sys.argv[1:]))
