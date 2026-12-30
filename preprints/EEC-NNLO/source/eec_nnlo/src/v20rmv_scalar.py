"""Subleading RV 11, with all unmeasured insertions before integrating the transverse plane."""
from v20rvjet_scalar import edges,Q,results,json,gzip,Counter,prod,defaultdict,Ctx,save_lines,time,factorial,Poly
from functools import lru_cache
from itertools import chain
def rows():
    with gzip.open(results/'v20rmv_raw.jsonl.gz','rt',encoding='utf8')as f:
        for l in f:
            c,E,N,k,P=json.loads(l)
            yield c,tuple(E),tuple(N),k,P

@lru_cache(None)
def shifts(N):
    m=len(N);n=sum(i<8 for i in N)
    ctx=Ctx.get(tuple('q%d'%i for i in range(7+m)))
    s=ctx.gens()[:6];a=ctx.gens()[6:-1];D=ctx.gens()[-1]
    zero=ctx.constant(0)
    L=[sum((x for x,j in zip(a[:n],N[:n]) if j>>i&1),zero)for i in range(3)]+[sum(a[n:],zero)]
    M=[sum((x for x,j in zip(a[n:],N[n:]) if j>>i&1),zero)for i in range(3)]+[zero]
    U=sum(x*L[i]*L[j]for x,(i,j)in zip(s,edges))
    B=sum(x*(L[i]*M[j]+M[i]*L[j])for x,(i,j)in zip(s,edges))
    def v(L):
        return [-sum(x*L[i+j-l]for x,(i,j)in zip(s,edges)if l in (i,j))for l in range(4)]
    return ctx,s,D,(U,*v(L)),(B,*v(M))
@lru_cache(2000)
def shift(N,G,leading):
    ctx,s,D,L,M=shifts(N)
    T=ctx.constant(1);X=ctx.constant(0)
    for i,p in enumerate(G):
        if p:
            if leading and M[i]:X=X*L[i]**p+p*M[i]*T*L[i]**(p-1)
            else:X*=L[i]**p
            T*=L[i]**p
    return T,X

def lower(E,N,r,P):
    m=len(N);n=sum(i<8 for i in N)
    ctx,s,D,L,M=shifts(N);zero=ctx.constant(0)
    tmp=defaultdict(dict)
    for t,v in P:
        tmp[tuple(t[6:11])][(*t[:6],*(0,)*m,t[11])]=Q(v)
    tab={e:ctx.from_dict(t)for e,t in tmp.items()}
    j=0
    while tab:
        nxt=defaultdict(lambda:zero);value=zero;first=zero
        for G,X in tab.items():
            if not X:continue
            u,*a=G
            Y,Z=shift(N,G,r==0)
            value+=X*Y
            if Z:first+=X*Z
            if u:nxt[(u-1,*a)]+=X*u*(2*u-2+D+2*sum(a))/(2*(j+1))
            for (i,k),z in zip(edges,s):
                if a[i]*a[k]:
                    B=a.copy();B[i]-=1;B[k]-=1
                    nxt[(u,*B)]+=X*z*a[i]*a[k]/(j+1)
        for r0,T in [(r,value),(1,first)]:
            for e,w in T.terms():
                f=tuple(map(int,e))
                p,q,x,t,y,z=f[:6];nu=f[6:-1];d=f[-1];eta=nu[n:]
                A=n-2-j-sum(eta)
                k=E.count(7)
                core=(p-E.count(3),q-E.count(5),t-E.count(6))
                powers=(x-E.count(9),y-E.count(10),z-E.count(12))
                ends=(E.count(14),E.count(13),E.count(11))
                assert sum(core)-k-A==-2+r0,(r0,E,N,core,A,f)
                assert sum(powers)-sum(ends)-sum(eta)-len(eta)==1-r0
                yield r0,(core,k,powers,ends,A,nu[:n],eta),d,w*prod(factorial(i)for i in eta)
        tab=nxt;j+=1
b=Poly([0,1]);D=4+2*b
@lru_cache(None)
def Ds(j):return D**j
@lru_cache(None)
def inc(v,i,x=1):return v[:i]+(v[i]+x,)+v[i+1:]
Pij=((0,1),(0,2),(1,2))
def insert(N,key,q):
    m,k,W,Z,d,nu,eta=key
    n=len(nu)
    for l,r in enumerate(Z):
        if r:yield (inc(m,2-l),k,W,inc(Z,l),d,nu,eta),q*(-r)
    H=2*d+len(eta)+sum(eta)-n-sum(nu)-2*b
    for j,v in enumerate(eta):
        X=inc(eta,j)
        yield (m,k,W,Z,d-1,nu,X),q*(v+1)*H
        for i in range(n):
            mask=N[i]^N[n+j]
            for l,g in enumerate((3,5,6)):
                if mask&g==g:yield (inc(m,l),k,W,Z,d,inc(nu,i),X),q*(-v-1)

def measure(det,key,q):
    m,k,W,Z,d,nu,eta=key
    for l,g in enumerate(Pij):
        t=inc(m,l)
        yield (t,k,W,Z,d,nu,eta),q*(-6-8*b)
        for i in g:
            if i in Pij[det]:yield (t,k,inc(W,i,-1),Z,d,nu,eta),q*(2+3*b)

def generate():
    t=time.time();stats=Counter()
    result=defaultdict(Poly)
    for i,(c,E,N,r,P) in enumerate(rows()):
        for r0,u,d,w in lower(E,N,r,P):
            result[c,N,r0,u]+=Ds(d)*w
        if i%100==0:print(i,len(result),time.time()-t,flush=True)
    print('direct',len(result),time.time()-t,flush=True)
    for (c,N,r,key),q in list(result.items()):
        if not r and q:
            for u,a in insert(N,key,q):
                result[c,N,1,u]+=a
    def data():
        for (c,N,r,key),p in sorted(result.items()):
            if p:
                stats[c,N,r]+=1
                yield [c,N,r,key,[str(w)for w in p.coeffs()]]
    save_lines(results/'v20rmv_scalar.jsonl.gz',data())
    print(sum(stats.values()),time.time()-t,flush=True)
    print(Counter({(c,r):sum(v for (d,N,k),v in stats.items()if (d,k)==(c,r))for c,N,r in stats}),flush=True)
def get(colors=None,chains=None):
    with gzip.open(results/'v20rmv_scalar.jsonl.gz','rt',encoding='utf8')as f:
        for line in f:
            c,N,r,key,p=json.loads(line)
            if colors and c not in colors or chains and tuple(N)not in chains:continue
            yield c,tuple(N),r,tuple(tuple(z) if isinstance(z,list)else z for z in key),Poly([Q(w)for w in p])
if __name__=='__main__':generate()
