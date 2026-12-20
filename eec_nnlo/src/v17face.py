"""Exact joint residues on the quotient torus of each raw RR fan face."""
from v16fifth import *
from flint import fmpz_mat
from itertools import product
import gzip,sys

def traces2(need,sources=('RRg','RRi','RRq','RRs'),full=False):
    out=defaultdict(lambda:C.constant(0))
    for src in sources:
        raw=defaultdict(lambda:C.constant(0))
        for c,w,E,N in rrblocks(src):
            E=tuple(sorted(E))
            if any(e in need for e,p in trans(E)):
                for i in range(len(w.coeffs()) if full else 2):
                    if w[i]:raw[c,i,E]+=N*((-1)**i*w[i])
        for (c,i,E),N in raw.items():
            for e,p in trans(E):
                if e in need:out[e,c,i]+=N.compose(*(C.gen(p.index(j))for j in range(10)))
        print(src,len(out),flush=True)
    T=defaultdict(dict)
    for (e,c,i),N in out.items():
        if N:T[e][c,i]={tuple(map(int,m)):v for m,v in N.terms()}
    return T

def gauge(V):
    k,n=V.shape
    for cols in combinations(reversed(range(n)),k):
        a=abs(int(fmpz_mat(V[:,cols].tolist()).det()))
        if a:return [j for j in range(n)if j not in cols],a
    raise ValueError

def fall(a,b,i):
    u,v=1,0
    for j in range(i):u,v=u*(a-j),v*(a-j)+u*b
    return u,v
def reduce_frac(N,denom):
    A=Counter();table={}
    for f,j in denom:
        const,F=f.factor()
        N=N/const**j
        for p,t in F:A[str(p)]+=int(t)*j;table[str(p)]=p
    # All factors lie in the same polynomial ring.
    out=[]
    for string,i in sorted(A.items()):
        p=table[string]
        while i:
            q,r=divmod(N,p)
            if r:break
            N=q;i-=1
        if i:out.append((p,i))
    return N,out
def pack(P):return [[list(map(int,m)),str(v)]for m,v in P.terms()]
def unpack(X,P):return X.from_dict({tuple(m):Q(v) for m,v in P})
def polys(ext):
    n=len(set(ext))+3;out=[]
    for j,f in enumerate(factors(ext)):
        A=defaultdict(list)
        for e,c in f.terms():
            e=tuple(map(int,e))
            A[e[n:-1]].append((e[:n],e[-1],c))
        out.append({m:(np.array([a for a,z,c in L]),[(z,c)for a,z,c in L])for m,L in A.items()})
    return out
def distribute(I,F):
    # Each axis occurs at most once. Append unordered blocks acting on
    # the four analytic functions of the unsourced polynomials.
    def rec(i,S,moves):
        if i==len(I):
            yield S,moves
            return
        for k in range(len(S)):
            yield from rec(i+1,S,moves[:k]+(moves[k]+(I[i],),)+moves[k+1:])
        for j in range(4):
            yield from rec(i+1,S+((j,(0,)*10),),moves+((I[i],),))
    yield from rec(0,F,((),)*len(F))

def face(ext,d,ids,L,T,P,order=4):
    V=np.array(d['rays'])[ids];n=V.shape[1];h=len(ids)
    free,det=gauge(V)
    X=ctx.get(tuple('t'+str(i)for i in range(n-h))+('z',))
    zero=(0,)*10;O=X.constant(1);Z=X.constant(0)
    basis=[1,1,3]+[ext.count(x)for x in sorted(set(ext))]
    weight=Q(det,2*prod(factorial(i-1)for i in basis[3:])*prod(d['slope'][j]for j in ids))
    base=V@basis
    low={};B=[];terms={}
    for j,M in enumerate(P):
        for m,(a,b)in M.items():
            k=j,m
            v=a@V.T
            low[k]=v.min(0)
            terms[k]=(a,b,v-low[k])
        B.append((j,zero))
        base+=(-1,-3,2,-3)[j]*low[B[-1]]
    keys=sorted(k for k in terms if k[1]!=zero)
    @lru_cache(None)
    def expand(m,start=0):
        if not any(m):return [()]
        out=[]
        for i in range(start,len(keys)):
            w=keys[i][1]
            if all(x>=y for x,y in zip(m,w)):
                out.extend((keys[i],)+p for p in expand(tuple(x-y for x,y in zip(m,w)),i))
        return out
    @lru_cache(None)
    def layer(k,r):
        a,b,v=terms[k]
        t=defaultdict(int)
        for u in np.where((v==r).all(1))[0]:
            z,c=b[u];t[tuple(map(int,a[u,free]))+(z,)]+=c
        return X.from_dict(dict(t))
    origin=(0,)*h
    H=[layer(k,origin)for k in B]
    assert all(H)
    counts=defaultdict(lambda:defaultdict(lambda:Z))
    colors=sorted(set(c for c,i in T))
    for string in L:
        m=tuple(map(int,string));w=(-1)**sum(m)*prod(map(factorial,m))
        wt={c:[T.get((c,i),{}).get(m,0) for i in (0,1)]for c in colors}
        if not any(any(v)for v in wt.values()):continue
        for F in expand(m):
            deficit=-base.copy()
            for k in F:deficit-=low[k]-low[B[k[0]]]
            if min(deficit)<0:continue
            assert max(deficit)<=1
            I=np.where(deficit)[0]
            val=Q(w,prod(factorial(q) for q in Counter(F).values()))
            assert order<=h<=order+1
            # Distribute Taylor derivatives to source factors or unsourced increments.
            for Hs,moves in distribute(I,F):
                times=tuple(sum(f[0]==j for f in Hs) for j in range(4))
                a,b=1,0
                for j,(q,t) in enumerate(zip((-1,-3,2,-3),(-3,-4,1,-2))):
                    u,v=fall(q,t,times[j]);a,b=a*u,b*u+a*v
                if not a and (not b or h==order):continue
                poly=O
                for k,M in zip(Hs,moves):
                    poly*=layer(k,tuple(int(i in M)for i in range(h)))
                    if not poly:break
                if not poly:continue
                for c,(x,y) in wt.items():
                    u=x*a if h==order else x*b+y*a
                    if u:counts[c][times]+=poly*(val*u)
                    if h==order+1 and x*a:counts['check'+c][times]+=poly*(val*x*a)
    out={}
    for c,M in counts.items():
        if not M:continue
        maxima=[max(v) for v in zip(*M)]
        N=sum((p*prod(f**(a-b) for f,a,b in zip(H,maxima,t))for t,p in M.items()),Z)
        if not N:continue
        assert not c.startswith('check')
        denom=[]
        for f,i,a in zip(H,maxima,(-1,-3,2,-3)):
            if i>a:denom.append((f,i-a))
            if i<a:N*=f**(a-i)
        N*=X.from_dict({tuple(basis[j]for j in free)+(0,):weight})
        N,fct=reduce_frac(N,denom)
        out[c]=[pack(N),[[pack(f),i] for f,i in fct]]
    return [ids,free,out]
def work(e):
    P=polys(e)
    return e,[face(e,data[e],ids,L,trace[e],P) for ids,L in jobs[e]]
def run():
    global data,jobs,trace
    data={tuple(d['masks']):d for d in json.load(open(root/'results/v16all.json'))}
    jobs={tuple(e):G for e,_,S in json.load(open(root/'results/v17third.json'))if (G:=[(ids,M)for ids,M in S if len(ids)>=4])}
    trace=traces2(jobs)
    start=time.time();out=[]
    with Pool(4) as pool:
        for i,(e,L) in enumerate(pool.imap(work,sorted(jobs))):
            if i%10==0:print(i,len(jobs),time.time()-start,flush=True)
            out.append([e,L])
    print(Counter((len(ids),len(free),tuple(M))for e,L in out for ids,free,M in L))
    with gzip.open(root/'results/v17res.json.gz','wt')as f:json.dump(out,f)
if __name__=='__main__':run()
