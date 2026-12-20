"""Exact outer, square-root transition and small-k T4 sources at z=1."""
from v20rfseven_guard import install,usage
if __name__=='__main__':install(930)
from v20backuv_chart import src,P,Q,U,weights,pull,defaultdict,Counter,lru_cache
from v20vseries_half import mul,plus,mzv,normal
from itertools import combinations_with_replacement,product
from time import monotonic
from pathlib import Path
import gzip,json,sys
MIN={'B':-1,'H':-5,'L':-2}
D={'B':U**2*(U-1)*(U-2),'H':U,'L':U*(U**4-1)}
L={'B':U**21*(U-1)**5*(U-2),'H':U**26*(U-1)**5,'L':U**10*(U*U-1)**3*(U*U+1)**4}
ROOT=Path(__file__).resolve().parents[1]
WORK=ROOT/'build/v20backuv'
@lru_cache(None)
def scaled(w):
    # S=1-t from zero to infinity, letter -1 (near) or 0 (far smaller).
    d={}
    for x in product(*[((1,)if i else (0,1))for i in w]):
        plus(d,mzv(x),(-1)**sum(x))
    return d
@lru_cache(None)
def boundary(c,w):
    # For t at the upper end, ordered scales are x then y/x, or yx,y,y/x.
    groups=((0,1,2,5),(3,4,6))if c!='H'else ((6,),(4,),(3,))
    r={j:i+1 for i,g in enumerate(groups)for j in g}
    r[7]=0;r[8]=len(groups)+1
    if any(t not in r for t in w):return {}
    A=[r[t]for t in w[::-1]]
    d={}
    for ix in combinations_with_replacement(range(len(groups)+1),len(A)):
        if any(i>a for i,a in zip(ix,A)):continue
        v=mzv(tuple(int(a==0)for i,a in zip(ix,A)if i==0))
        for j in range(1,len(groups)+1):
            v=mul(v,scaled(tuple(int(a==j)for i,a in zip(ix,A)if i==j)))
        plus(d,v,(-1)**len(w))
    return normal(d)
@lru_cache(None)
def head(c,t):
    (i,x),(j,y)=pull(c,t)
    a,b=[next(n for n,r in enumerate(p[0].coeffs())if r) for p in (x,y)]
    return i-j,a-b,x[0][a]/y[0][b]
def tangent(c,state):
    logs,d,w=state
    assert all(head(c,t)[2]==1 for t in logs)
    if logs:return {}
    v=boundary(c,w)
    if not d:return {k:Q(str(q))for k,q in v.items()}
    if not v:return {}
    assert len(d)==1 and set(v)=={0}
    m,l,a=head(c,d[0])
    if (m,l)>(0,0):return {}
    assert a==(-1 if (m,l)<(0,0) else 1)
    return {1:a*Q(str(v[0]))}
def roots(c,p):
    if c=='L':
        factors=((U,0,Q(1,2)),(U**2-1,1,1),(U**2+1,-1,1))
    else:factors=[(U-i,i,1)for i in (0,1,2)]
    for f,i,n in factors:
        while p and not p%f:
            yield i,n
            p//=f
    assert len(p)==1,(c,p)
@lru_cache(None)
def leading(c):
    states,E,order=src.connection()
    out={}
    for i in order:
        p=defaultdict(Q)
        for j,q in tangent(c,states[i]).items():
            p[(),j]+=q
        for h,t,m in E[i]:
            for k,(_,p0)in zip((m,-m),pull(c,t)):
                for a,u in roots(c,p0[0]):
                    for (w,j),v in out[h].items():p[(a,)+w,j]+=k*u*v
        out[i]={k:v for k,v in p.items()if v}
    return out

def exact(x,y):
    q,r=divmod(x,y)
    assert not r,(x,y,r)
    return q
def logseries(c,t,ds,N):
    def single(i,p):
        h=[exact(x*ds[j],p[0])for j,x in enumerate(p[:N+1])]
        a=[P([i])]
        for n in range(1,N+1):
            y=h[n]*n if n<len(h)else P()
            for j in range(1,min(n,len(h))):
                y-=h[j]*a[n-j]
            a.append(y)
        return a
    x,y=[single(i,p)for i,p in pull(c,t)]
    return [a-b for a,b in zip(x,y)]

def pure(c,N,show=False):
    st=monotonic()
    states,E,order=src.connection()
    init=leading(c)
    ds=[D[c]**i for i in range(N+1)]
    V={t:logseries(c,t,ds,N)for t in {t for e in E for h,t,m in e}}
    out={}
    for l,i in enumerate(order):
        if show and l%125==0:print(c,'pure',l,round(monotonic()-st,2),usage(),flush=True)
        a=defaultdict(P)
        for (w,j),r in init[i].items():a[0,w,j]=P([r])
        links=[(h,m,V[t])for h,t,m in E[i]if any(V[t])]
        for h,m,g in links:
            if g[0]:
                for (k,w,j),x in out[h][0].items():
                    a[k+1,w,j]+=x*Q(m,k+1)*g[0][0]
        seq=[{k:v for k,v in a.items()if v}]
        for n in range(1,N+1):
            rhs=defaultdict(P)
            for h,m,g in links:
                for j in range(n+1):
                    if not g[j]:continue
                    p=g[j]*m if m!=1 else g[j]
                    for k,x in out[h][n-j].items():
                        rhs[k]+=p*x
            u={}
            for k,w,l0 in list(rhs):
                for j in range(k):rhs.setdefault((j,w,l0),P())
            for (k,w,l0) in sorted(rhs,reverse=True):
                q=rhs[k,w,l0]
                if (k+1,w,l0)in u:q-=u[k+1,w,l0]*(k+1)
                if q:u[k,w,l0]=q/Q(n)
            seq.append(u)
        out[i]=seq
    return out

def pack(c,p,j=0):
    if c!='L' or not p:return p
    q=p.coeffs()
    assert not any(q[1-j::2])
    return P(q[j::2])

def unpack(c,p):
    if c!='L':return p
    return p(U*U)*U

def state_iter(c,N,show=False,chosen=None):
    # Apply e dlog P to each incoming series by short division. Only the
    # current source row and a history of deg_e(P) coefficients are needed.
    st=monotonic()
    states,E,order=src.connection()
    init=leading(c)
    ds=[D[c]**i for i in range(N+1)]
    @lru_cache(None)
    def coeff(t):
        out=[]
        for sign,(i,p)in zip((1,-1),pull(c,t)):
            a=[pack(c,exact(x*ds[j],p[0])) for j,x in enumerate(p[:N+1])]
            out.append((sign,i,a))
        return out
    out={}
    for idx,i in enumerate(order if chosen is None else chosen):
        if show and idx%125==0:print(c,'short',idx,round(monotonic()-st,2),usage(),flush=True)
        target=[defaultdict(P)for _ in range(N+1)]
        for h,t,m in E[i]:
            F=out[h]
            for sign,offset,a in coeff(t):
                k=m*sign
                if offset:
                    for r,row in enumerate(F):
                        for w,v in row.items():target[r][w]+=v*(offset*k)
                if len(a)==1:continue
                last=[{}for _ in a]
                for r in range(1,N+1):
                    Z=defaultdict(P)
                    for l in range(1,min(r+1,len(a))):
                        if not a[l]:continue
                        Y=last[(r-l)%len(a)]
                        p=a[l]
                        for w,v in F[r-l].items():
                            z=(v*l if l>1 else v)-Y.get(w,0)
                            if z:Z[w]+=p*z
                        for w,v in Y.items():
                            if w not in F[r-l]:Z[w]-=p*v
                    last[r%len(a)]=Z
                    for w,v in Z.items():
                        if v:target[r][w]+=v*k
        a={(0,w,j):P([r])for (w,j),r in init[i].items()}
        for (k,w,j),v in target[0].items():
            if v:a[k+1,w,j]=v/Q(k+1)
        seq=[a]
        for n,rhs in enumerate(target[1:],1):
            u={}
            for k,w,j in list(rhs):
                for h in range(k):rhs.setdefault((h,w,j),P())
            for (k,w,j),v in sorted(rhs.items(),reverse=True):
                if (k+1,w,j)in u:v-=u[k+1,w,j]*(k+1)
                if v:u[k,w,j]=v/Q(n)
            seq.append(u)
        if src.degree(states[i])<3:out[i]=seq
        yield i,seq

def compact_pure(c,N,show=False):
    return dict(state_iter(c,N,show))

def compressed(c,N,groups=None):
    ds=[D[c]**h for h in range(N+1)]
    for col,b,rows,(i,p),(j,q) in weights(c,groups):
        m=i-j-MIN[c]
        assert m>=0
        if m>N:continue
        h=exact(L[c],q[0])
        t=[exact(v*ds[r],q[0])for r,v in enumerate(q[:N+1])]
        A=[P()]*m
        for l in range(N+1-m):
            y=p[l]*h*ds[m+l] if l<len(p)else P()
            for r in range(1,min(l+1,len(t))):
                if t[r]:y-=t[r]*A[m+l-r]
            A.append(y)
        yield col,b,rows,A

def terminal_components():
    states,E,order=src.connection()
    by_index=defaultdict(set)
    groups=list(src.grouped().items())
    early=set()
    for idx,(_,g)in enumerate(groups):
        d={src.degree(states[i])for i,_ in g}
        assert len(d)==1
        if d=={3}:
            for i,t in g:by_index[i].add(idx)
        else:early.add(idx)
    yield [i for i in order if src.degree(states[i])<3],[groups[j]for j in sorted(early)]
    pending=set(by_index)
    while pending:
        stack=[min(pending)];covered=set();matched=set()
        while stack:
            i=stack.pop()
            if i in covered:continue
            covered.add(i)
            for j in by_index[i]:
                if j in matched:continue
                matched.add(j)
                stack.extend(k for k,q in groups[j][1]if k not in covered)
        pending-=covered
        yield sorted(covered),[groups[j]for j in sorted(matched)]

def block_iter(c,N,show,compact):
    if not compact:
        st=pure(c,N,show)
        for a in compressed(c,N):yield st,a
        return
    parts=list(terminal_components())
    order=[i for block,_ in parts for i in block]
    assert sorted(order)==list(range(len(src.connection()[0])))
    sig=state_iter(c,N,show,order)
    for block,groups in parts:
        x={}
        for i in block:
            j,u=next(sig)
            assert j==i
            x[j]=u
        for a in compressed(c,N,groups):yield x,a

def output(c,nmax,show=False,compact=True):
    st=monotonic()
    N=nmax-MIN[c]
    acc=[defaultdict(P)for _ in range(N+1)]
    for idx,(states,(col,b,terms,A)) in enumerate(block_iter(c,N,show,compact)):
        if show and idx%125==0:print(c,'weights',idx,round(monotonic()-st,2),usage(),flush=True)
        if compact:A=[pack(c,p,1)for p in A]
        m=next(i for i,p in enumerate(A)if p)
        for l in range(N-m+1):
            tmp=defaultdict(P)
            for i,q in terms:
                for k,p in states[i][l].items():tmp[k]+=q*p
            for k,p in tmp.items():
                if not p:continue
                key=(col,b,*k)
                for r in range(m,N-l+1):
                    if A[r]:acc[l+r][key]+=A[r]*p
    result={j+MIN[c]:{k:unpack(c,p)if compact else p for k,p in row.items()if p}for j,row in enumerate(acc)}
    if show:print(c,'done',round(monotonic()-st,2),usage(),{j:len(x)for j,x in result.items()},flush=True)
    return result
def save(c,nmax):
    data=output(c,nmax,True)
    WORK.mkdir(parents=True,exist_ok=True)
    for n,row in data.items():
        obj=[[*k,list(map(str,v.coeffs()))]for k,v in row.items()]
        (WORK/f'{c}{n}.gz').write_bytes(gzip.compress(json.dumps(obj).encode(),mtime=0))
def read(c,n):
    if n<MIN[c]:return {}
    obj=json.loads(gzip.decompress((WORK/f'{c}{n}.gz').read_bytes()))
    return {(a,b,l,tuple(w),j):P([Q(q)for q in v])for a,b,l,w,j,v in obj}
if __name__=='__main__':
    for arg in sys.argv[1:]:save(arg[0],int(arg[1:]))

