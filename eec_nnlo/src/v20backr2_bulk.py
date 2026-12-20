"""Iterated finite parts in x,y at a fixed W. This file does not yet add
lower-dimensional endpoint terms from changes of the rapidity scale."""
from v20rfguard import guard
if __name__=='__main__':guard(860)
from v20backr2_taylor import *
from v20rayform import Set,Stage,Mat,eye,zero,deg,coefficients
from v20rfringnat import native,strong,finish,mem
from v20rvjet_rat import Series,reg,gamma
from v20r00 import mzv
from v20penraw import compact
from v20rhard_compact import shrink
import sympy as sp
import gc

@cache
def charts():
    J=json.loads((results/'v20backr2_atlas.json').read_text())
    return {(k,tuple(N),j):v for k,N,j,n,v in J}
@cache
def scheme(kind,N,tag):
    angle={'XG':1,'YG':2}.get(tag,0)
    size,cost,order,piv=charts()[kind,N,angle]
    x,y,*u=ring().gens()
    one=ring().constant(1)
    z=[one if i==piv else u.pop(0)for i in range(len(N))]
    P=init(kind,N,piv,angle)
    H,F=P[-2:]
    m=[x,y,1+x,1+y,x+y,1+x+y]if kind=='T'else[x,y,1+x,1+y,one,one]
    if angle:m.extend(P[-5:-2])
    m+=z+[H,F]
    s=[0,0,-3,-3,0,0]if kind=='D'else[0,0,0,0,0,-3]
    if tag in ('Xf','Yf'):
        s[int(tag=='Yf')]+=2;s[4]-=2
    elif tag=='G' or angle:
        s[4]-=2;s[5]-=1
        if angle:
            s[angle-1]+=1
            s.extend([0,-2,1])
        else:s[0]+=1;s[1]+=1
    s+=[0]*len(N)+[-2,1]
    T=Counter()
    for f,a in zip(m,s,strict=True):
        for k,w in facts(f):T[k]+=w*a
    D={k:Mat([[v]])for k,v in T.items()}
    S=Set(D)
    indices=tuple(S.product([(f,1)])[1]for f in m)
    @lru_cache(70000)
    def conv(u):
        v=list(S.one[1])
        for k,x in zip(u,indices,strict=True):
            if k:
                for a,t in enumerate(x):
                    if t:v[a]+=t*k
        v[S.lookup[next(iter(facts0[0]))]]-=1
        v[S.lookup[next(iter(facts0[1]))]]-=1
        return tuple(v)
    facts0=[dict(facts(f))for f in [x,y]]
    K=len(order)+2-int(bool(angle))
    assert K<=8
    return D,tuple(order),K,conv

@cache
def common(tag,K):
    # e^(-3 gamma b) cos(pi b) Γ(1-b)/(2h Γ(h))
    # times transverse angular factor.
    slopes=[-1,-1,-1] # cos introduces ±1 cancelling one Γ(1+b)
    den=[2,-2]
    if tag in('XY','Xf','Yf'):slopes.extend([1,1]);den.append(2)
    assert sum(slopes)-sum(den)==-3
    from v20kq import expgen
    G=expgen(lambda j:(-1)**j*(sum(v**j for v in slopes)-sum(v**j for v in den)),K)
    return [sum((-1)**(j-i)*G[i]for i in range(j+1))/2 for j in range(K+1)]

@lru_cache(40000)
def terms(kind,N,k,p,A):
    T=defaultdict(R)
    for n,e,(i,j,u,m),t,r,w in taylor(kind,N,k,p):
        for tag,a,d,h,num in reduce_angle(i,j,u,m):
            for key,g,lam,q in angular(tag,a,d):
                pref=b if lam else b**2
                x=pref*poch(A+r,-1)*q*w*num
                if x and x.val()<0:raise ValueError((key,a,d,x.val()))
                T[n,key,plus(e,plus(h,g))+lam,t,r]+=x
    return tuple((*k,x)for k,x in T.items()if x)

def transform(kind,N,rows,tag0=None):
    output=defaultdict(lambda:defaultdict(Poly))
    for (c,k,p,A,v),w in rows.items():
        if not w:continue
        H=2*A-len(N)-sum(v)
        for n,tag,h,t,r,x in terms(kind,N,k,p,A):
            if tag0 and tag0!=tag:continue
            D,order,K,conv=scheme(kind,N,tag)
            u=conv(h+plus(v,t)+(H,-A-r))
            key=c,n,tag
            assert x.v[0]
            output[key][u]+=w*series(x,K)
    return output

@lru_cache(70000)
def series(x,K):
    return Poly((Series(x.u.coeffs(),prec=K+1)/Series(x.v.coeffs(),prec=K+1)).coeffs())

def engine(D,T,order,K,show=False):
    Z=mzv(K);C=Z.base
    A={k:Mat([[v[i]]for i in range(K+1)])for k,v in T.items()if v}
    signed=False
    st=time.monotonic()
    for i,j in enumerate(order):
        if not A:return []
        if len(A)>100:
            A=shrink(A,Set(D).keys,min(4,len(order)-i))
        if not A:return []
        L=Stage(D,order[i:])
        k=Set(D).lookup.get(L.x0)
        drop=k is None or all(u[k]>=0 for u in A)
        if show:print('stage',j,L.n,len(A),L.s,drop,mem(),round(time.monotonic()-st,2),flush=True)
        if i+1==len(order)and any(c!=1 for u in L.flags for k,c in u):
            signed=True
            L.E=eye(L.dim);L.out=zero(L.dim,1)
            L.outconn={f:None for f in D if not deg(f)[j]}
        else:D,C=L.advance(C,Z,drop)
        if len(order)-i>=4 and len(A)>100:
            try:A=native(A,L,K,1,False,900000,0)
            except OverflowError:A=strong(A,L,K+1,1,show)
        else:A=strong(A,L,K+1,1,False)
    h=sum(A.values(),zero(K+1,L.dim if signed else C.nrows()))
    if not h:return []
    return finish(L,C,Z,h,show=show)if signed else coefficients(h,C,Z,K)

def solve(g,show=False,allow=None,tag0=None):
    kind,N=list(groups())[g];st=time.monotonic()
    A=raw(kind,N,allow)
    if show:print('raw',g,kind,N,len(A),mem(),round(time.monotonic()-st,2),flush=True)
    data=transform(kind,N,A,tag0)
    del A
    if show:print('table',[(k,len(v))for k,v in data.items()],mem(),round(time.monotonic()-st,2),flush=True)
    for (c,n,tag)in sorted(data):
        tab=data[c,n,tag]
        D,order,K,_=scheme(kind,N,tag)
        v=engine(D,tab,order,K,show)
        if not v:continue
        P=common(tag,K)
        ans=[sp.expand(sum(v[i]*P[j-i]for i in range(j+1)))for j in range(K+1)]
        if show:print('finish',g,c,n,tag,len(v),[str(q)for q in ans],round(time.monotonic()-st,2),flush=True)
        yield [c,n,tag,order.index(0)<order.index(1),[[j-K,str(q)]for j,q in enumerate(ans)if q]]

def output(g):return results/f'v20backr2_bulk_{g:03d}.json'
def run(start=0,end=999,show=False):
    for g,(k,N)in enumerate(groups()):
        if not start<=g<end or output(g).exists():continue
        t0=time.monotonic()
        Y=list(solve(g,show))
        output(g).write_text(json.dumps(dict(i=g,kind=k,N=N,entries=Y),separators=(',',':'))+'\n',encoding='utf8')
        print(g,k,N,len(Y),round(time.monotonic()-t0,2),mem(),flush=True)
        scheme.cache_clear();terms.cache_clear();series.cache_clear();gc.collect()
if __name__=='__main__':run(*map(int,sys.argv[1:]))
