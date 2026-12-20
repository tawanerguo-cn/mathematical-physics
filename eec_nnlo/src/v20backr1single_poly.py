"""One-axis Taylor and projective expansion. H(X,Y) rates are kept separate."""
from v20rfseven_guard import install,usage
if __name__=='__main__':install(885)
from v20backr1single_sel import *
from itertools import combinations,groupby
from flint import fmpq_mpoly_ctx as Ctx
Z=(0,0,0,0)
def add(a,b):return tuple(i+j for i,j in zip(a,b))
def sub(a,b):return tuple(i-j for i,j in zip(a,b))
def mul(a,k):return tuple(i*k for i in a)
def unit(n,i):return tuple(int(j==i)for j in range(n))
def swap(p):return p[1],p[0],p[3],p[2]
P0=P([1]);b0=P([0,1])
# Coefficients of S_m=t^d s_m + ... . X,Y,1-X,1-Y exponents.
base={3:(0,0,1,1),5:(0,1,1,0),9:(0,1,1,0),6:(1,0,0,1),10:(1,0,0,1),12:(1,1,0,0),
    7:(0,0,1,0),11:(0,0,0,1),13:(0,1,0,0),14:(1,0,0,0),15:Z}
@cache
def shape(M,U):
    n=len(M);F=[];T=Counter()
    for i,j in combinations(range(n),2):
        m=M[i]^M[j]
        if m.bit_count()<2:continue
        v=U[i]+U[j]+int(m in (6,9))-1
        h=add(unit(n,i),unit(n,j))
        assert v>=0
        if not v:F.append((i,j,m))
        else:T[v,base[m],h]+=1
        if m in (5,7,10,11):
            T[v+1,base[m],h]-=1
            if m in (7,11):T[v+1,base[18-m],h]+=1
    return tuple(F),tuple((v,a,h,w)for (v,a,h),w in T.items()if w)
@cache
def choose(i,n):
    return prod((i-u for u in range(n)),start=1)//factorial(n)
@cache
def outer(h,c,d,k):
    """(1-t)^(h-b) (1+t(A/D-1))^c (1+t(D/A-1))^d."""
    out=defaultdict(P)
    for i in range(k+1):
        for j in range(k-i+1):
            r=k-i-j
            a=prod((b0-h+u for u in range(r)),start=P0)/factorial(r)
            a*=choose(c,i)*choose(d,j)
            if not a:continue
            for m in range(i+1):
                for t in range(j+1):
                    out[m-t]+=a*(comb(i,m)*comb(j,t)*(-1)**(i+j-m-t))
    return tuple(((0,0,l,-l),q)for l,q in out.items()if q)
@cache
def initial(E):
    c=Counter(E)
    k=(-c[6]-c[10]-c[12]-c[14],-c[5]-c[9]-c[12]-c[13],
        2-c[3]-c[5]-c[9]-c[7],2-c[3]-c[6]-c[10]-c[11])
    return k,-c[5]-c[10],-c[11],-c[7]
@lru_cache(30000)
def current(m,E):
    a,i,l,g,q,z=m;p,h,c,d=initial(E)
    return add(p,(g+q+z,i+l+z,a+i+l,a+g+q)),h+i+q,c,d
@lru_cache(10000)
def inner(M,U,L,total,k):
    n=len(M);zero=(0,)*n
    if not k:return ((Z,zero,L,P0),)
    A,Q0=shape(M,U)
    # (1+t sum V)^(2L-N-sum(nu)-2b)
    p=P([2*L-n-total,-2])
    H=defaultdict(P);J=Counter({zero:1});w=P0
    for i in range(k+1):
        next0=Counter()
        for v,t in J.items():
            H[i,v]+=w*t
            for j,a in enumerate(U):
                if a:next0[add(v,unit(n,j))]+=t
        J=next0;w=w*(p-i)/(i+1)
    # (F0+t F1+t^2 F2)^(-L+b) together with Gamma(L-b)
    last=Counter({(0,Z,zero):1});out=defaultdict(P)
    for h in range(k+1):
        nxt=Counter()
        for (d,q,v),a in last.items():
            for (l,t),x in H.items():
                if d+l==k:out[q,add(v,t),L+h]+=x*Q(a*(-1)**h,factorial(h))
            for m,j,r,u in Q0:
                if d+m<=k:nxt[d+m,add(q,j),add(v,r)]+=a*u
        last=nxt
    return tuple((p,v,l,w)for (p,v,l),w in out.items()if w)
def merge(x,y):
    if not y:return x
    if x is None:return y
    return x+y
@lru_cache(2048)
def parse(j,v):return P([0]*j+[Q(v)])
def group(rows):
    D=defaultdict(P)
    for i,(s,M,E,U,v),c,data in rows:
        for k,a,m,nu,j,q in data:
            D[M,E,U,c,k,a,tuple(m),tuple(nu)]+=parse(j,q)
    return D
@lru_cache(100)
def scope(n):
    B=Ctx.get(('X','Y','b')+tuple('u%d'%i for i in range(n)))
    x,y,h,*u=B.gens()
    return B,(x,y,1-x,1-y),h,u
def mon(g,p):return prod((x**j for x,j in zip(g,p)if j),start=g[0]**0)
def join(R,k,p,a,H):
    if not a:return
    if k in R:
        q,c=R[k]
        z=tuple(map(min,p,q))
        a=a*mon(H,sub(p,z))+c*mon(H,sub(q,z))
        p=z
    if a:R[k]=p,a
    elif k in R:del R[k]
def clean(p,a,H):
    p=list(p)
    for i,t in enumerate(H):
        while a:
            c,r=divmod(a,t)
            if r:break
            p[i]+=1;a=c
    return tuple(p),a
def chunk(a,b):
    t0=time.monotonic();out={};size=0;cnt=Counter()
    for i,rows in groupby(records(a,b),key=lambda v:v[0]):
        S=group(rows);size+=len(S)
        T=defaultdict(lambda:defaultdict(Q))
        for (M,E,U,c,k,lap,m,nu),w in S.items():
            if not w:continue
            x,h,d,f=current(m,E)
            L=len(M)-2-lap
            for j in range(k+1):
                for q,g in outer(h,d,f,k-j):
                    p=add(x,q)
                    tab=T[M,U,c,L,j,p]
                    for h0,r in enumerate((w*g).coeffs()):
                        if r:tab[h0,*nu]+=r
        for (M,U,c,L,k,p),tab in T.items():
            B,H,_,u=scope(len(M))
            y=B.from_dict({(0,0,*d):q for d,q in tab.items()if q})
            join(out,(M,U,c,L,k),p,y,H)
        if i%40==0:print('group',i,size,len(out),round(time.monotonic()-t0,2),usage(),flush=True)
    total=sum(len(w)for p,w in out.values());ans={}
    for (M,U,c,L,k),(p,w)in out.items():
        B,H,h,u=scope(len(M))
        p,w=clean(p,w,H)
        bins=defaultdict(dict)
        for d,q in w.terms():bins[sum(d[3:])][tuple(map(int,d))]=q
        for deg,D in bins.items():
            y=B.from_dict(D)
            for dx,v,l,z in inner(M,U,L,int(deg),k):
                a=mon(u,v)*sum((h**j*q for j,q in enumerate(z.coeffs())if q),B.constant(0))
                join(ans,(M,U,c,l),add(p,dx),y*a,H)
    print('expanded',a if isinstance(a,int)else '',b,size,total,len(ans),sum(len(w)for p,w in ans.values()),round(time.monotonic()-t0,1),usage(),flush=True)
    return ans
def path(a,b):return results/f'v20backr1single_poly_{a}_{b}.jsonl.gz'
def save(a,b):
    ans=chunk(a,b)
    def gen():
        for (M,U,c,l),(p,w)in sorted(ans.items()):
            H=scope(len(M))[1];p,w=clean(p,w,H)
            if w:yield [M,U,c,l,p,[[list(map(int,h)),str(q)]for h,q in w.terms()]]
    save_lines(path(a,b),gen())
def read(a,b):
    with gzip.open(path(a,b),'rt',encoding='utf8')as h:
        for v in h:
            M,U,c,L,p,w=json.loads(v)
            B,H,_,u=scope(len(M))
            yield (tuple(M),tuple(U),c,L),tuple(p),B.from_dict({tuple(h):Q(q)for h,q in w})
def ranges():
    return [(i,min(i+200,1016))for i in range(0,1016,200)]
if __name__=='__main__':
    for a,b in ranges():
        if src(a,b).with_suffix('.json').exists()and not path(a,b).exists():save(a,b)
