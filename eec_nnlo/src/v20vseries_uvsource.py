"""Tangential data for the z=0 expansion of the two-energy four-body solution."""
from collections import Counter,defaultdict
from functools import lru_cache
from math import comb
from flint import fmpq as Q,fmpq_poly as P
from v20four_k import parse,description,jsonload,variable
from v20vseries_half import normal,endpoint,mul,plus,mzv,anchor_hg
X=P([0,1])
D=X*(1-X)*(1-2*X)
@lru_cache(None)
def raw():return jsonload('k')
@lru_cache(None)
def factors(s):
    out=Counter()
    r=parse(s)
    if not r:return {}
    for p,sign in ((r.num,1),(r.den,-1)):
        for f,n in p.factor()[1]:
            if f.degrees()[1] or f.degrees()[2]:out[variable(f)]+=sign*int(n)
    return {i:c for i,c in out.items()if c}
def degree(i):
    l,d,w=i
    return len(l)+2*len(d)+len(w)
@lru_cache(None)
def difference(u,v):
    return description(parse(u)-parse(v))
def children(i):
    l,d,w=i
    for j,p in enumerate(l):yield p,(l[:j]+l[j+1:],d,w),1
    for j,p in enumerate(d):
        if p!='1':
            L=description(1-parse(p))
            yield p,(tuple(sorted(l+(L,))),d[:j]+d[j+1:],w),-1
    alphabet=raw()['alphabet_t']
    path=('1',)+tuple(alphabet[k]for k in w)+('0',)
    for j,i in enumerate(w):
        for s,v in ((1,j),(-1,j+2)):
            if path[j+1]!=path[v]:
                yield difference(path[j+1],path[v]),(l,d,w[:j]+w[j+1:]),s
@lru_cache(None)
def connection():
    r=raw()
    acts=[tuple(map(tuple,w))for w in r['states']]
    index={s:i for i,s in enumerate(acts)}
    def idx(s):
        if s not in index:
            index[s]=len(acts);acts.append(s)
        return index[s]
    A=[]
    for i,state in enumerate(acts):
        ed=Counter()
        for p,tail,m in children(state):
            for u,c in factors(p).items():ed[idx(tail),u]+=c*m
        links=[(j,k,c)for (j,k),c in ed.items()if c]
        if i<len(r['matrix']):
            want=set(map(tuple,r['matrix'][i]))
            assert {(j,k,c)for j,k,c in links if 'k'in k}==want
        A.append(links)
    order=sorted(range(len(acts)),key=lambda i:degree(acts[i]))
    assert all(degree(acts[j])+1==degree(acts[i])for i,ed in enumerate(A)for j,k,c in ed)
    return acts,A,order

def polys(rows):
    """List of polynomials in k, indexed by powers of z."""
    d=defaultdict(dict)
    for e,c in rows:
        assert not e[0] and not any(e[3:])
        d[int(e[2])][int(e[1])]=Q(str(c))
    out=[]
    for n in range(max(d)+1):
        if not d[n]:out.append(P())
        else:out.append(P([d[n].get(i,0) for i in range(max(d[n])+1)]))
    return out

@lru_cache(None)
def lead(t,side):
    def mon(p):
        f=polys(p.terms())
        j=next(i for i,v in enumerate(f)if v)
        a=f[j](1-X)if side else f[j]
        k=next(i for i,y in enumerate(a.coeffs())if y)
        return j,k,a[k]
    r=parse(t)
    a,b,c=mon(r.num);d,e,f=mon(r.den)
    return a-d,b-e,c/f

@lru_cache(None)
def gpl0(w,side):
    """Tangential value of G(w;1) at z=0 then k=0 or 1."""
    if not set(w)<=set((1,3,7,8)):return {}
    # 1/k goes to infinity at k=0, 1/X goes to infinity at k=1.
    if (3 if side else 1)in w:return {}
    rev=tuple({7:1,8:0,3:3,1:3}[t]for t in w[::-1])
    v={}
    for l in range(len(w)+1):
        a,b=rev[:l],rev[l:]
        if 1 in b:continue
        t=endpoint(tuple(int(i==1) for i in a))
        h=anchor_hg((1,0,2),(),b)
        plus(v,mul(t,h),(-1)**len(w))
    return normal(v)
def tangential(state,side):
    l,d,w=state
    for u in l:
        i,j,c=lead(u,side)
        assert c==1,(u,i,j,c)
    if l:return {}
    if not d:return gpl0(w,side)
    assert len(d)==1
    i,j,c=lead(d[0],side)
    if (i,j)>(0,0):return {}
    h=gpl0(w,side)
    if not h:return {}
    assert set(h)=={0},(d,w,h)
    if (i,j)==(0,0):
        assert c==1
        return {1:h[0]}
    assert c==-1
    return {1:-h[0]}

@lru_cache(None)
def decomposition(t):
    p=polys(parse(t).num.terms())
    r=next(i for i,q in enumerate(p)if q)
    y=p[r]
    a=[]
    for i in (0,1,2):
        d=(X,X-1,2*X-1)[i]
        while not y%d:y//=d;a.append(i)
    assert len(y)==1,(t,p)
    b=[(D**i*p[r+i])/p[r] for i in range(1,len(p)-r)]
    return r,tuple(a),b

def at_zero(side):
    states,A,order=connection()
    src={}
    for i in order:
        v=defaultdict(Q)
        for j,r in tangential(states[i],side).items():
            assert isinstance(j,int),(states[i],j)
            v[(),j]+=Q(str(r))
        for j,p,c in A[i]:
            for a in decomposition(p)[1]:
                if side and a!=2:a=1-a
                for (w,k),x in src[j].items():v[(a,)+w,k]+=c*x
        src[i]={key:q for key,q in v.items()if q}
    return src

@lru_cache(None)
def logs(t,N):
    """Return D^n [z^n] z dlog(t)/dz, n>=0."""
    r,a,H=decomposition(t)
    g=[P([r])]
    for n in range(1,N+1):
        x=H[n-1]*n if n<=len(H)else P()
        for j in range(1,min(n-1,len(H))+1):x-=H[j-1]*g[n-j]
        g.append(x)
    return g

def pure(side,N):
    """Series of each Phi with L=log z kept formal. Dict key (L power,k word,zeta)."""
    states,A,order=connection()
    leading=at_zero(side)
    src={}
    for i in order:
        p=defaultdict(P)
        for (w,j),x in leading[i].items():p[0,w,j]=P([x])
        links=[(j,c,logs(t,N))for j,t,c in A[i]if t not in ('k','k - 1')]
        for j,c,g in links:
            if g[0]:
                for (k,w,m),v in src[j][0].items():p[k+1,w,m]+=v*(Q(c,k+1)*g[0][0])
        seq=[{key:v for key,v in p.items()if v}]
        for n in range(1,N+1):
            rhs=defaultdict(P)
            for j,c,g in links:
                for r in range(n+1):
                    a=g[r]
                    if not a:continue
                    if c!=1:a=a*c
                    for key,v in src[j][n-r].items():rhs[key]+=a*v
            u={}
            for k,w,m in list(rhs):
                for h in range(k):rhs.setdefault((h,w,m),P())
            for (k,w,m)in sorted(rhs,reverse=True):
                t=rhs[k,w,m]
                if (k+1,w,m)in u:t-=u[k+1,w,m]*(k+1)
                if t:u[k,w,m]=t/Q(n)
            seq.append(u)
        src[i]=seq
    return src

L=(X*(1-X))**7*(1-2*X)
def weights(N):
    """Yield column, basis and [D^r L z^(r-5)]-rescaled rational Taylor data."""
    data=raw()
    powers=[D**i for i in range(N+1)]
    @lru_cache(None)
    def den(r):
        q=polys(r)
        j=next(i for i,a in enumerate(q)if a)
        assert j<=5
        h=L/q[j]
        polys0=[a*powers[i]/q[j]for i,a in enumerate(q[j:N+j+1])]
        return 5-j,h,polys0
    for col,w in enumerate(data['weights']):
        for i,num,q in w:
            s,h,b=den(tuple((tuple(e),x)for e,x in q))
            if s>N:continue
            split=defaultdict(list)
            for e,c in num:split[e[3]].append((tuple(e[:3]),c))
            for order,t in split.items():
                p=polys(t)
                if s+next(j for j,a in enumerate(p)if a)>N:continue
                A=[P()]*s
                for j in range(N+1-s):
                    y=p[j]*h*powers[s+j]if j<len(p)else P()
                    for l in range(1,min(j+1,len(b))):
                        if b[l]:y-=b[l]*A[s+j-l]
                    A.append(y)
                yield col,order,i,A

def direct(nmax,side=0):
    """Y[r] is the k-dependent numerator at z^(r-5) before applying P(b)."""
    N=nmax+5
    src=pure(side,N)
    acc=[defaultdict(P)for m in range(N+1)]
    for col,order,i,A in weights(N):
        for r,p in enumerate(A):
            if p:
                for l in range(N+1-r):
                    dest=acc[r+l]
                    for key,x in src[i][l].items():
                        dest[col,order,*key]+=p*x
    return [{k:v for k,v in g.items()if v}for g in acc]

@lru_cache(None)
def grouped():
    """Rationally collect proportional weights before the costly power products."""
    groups=defaultdict(list)
    for c,w in enumerate(raw()['weights']):
        for i,p,q in w:
            split=defaultdict(list)
            for e,v in p:split[e[3]].append((tuple(e[:3]),Q(str(v))))
            qc=Q(str(q[0][1]))
            den=tuple((tuple(e),Q(str(v))/qc)for e,v in q)
            for b,row in split.items():
                pc=row[0][1]
                key=tuple((e,v/pc)for e,v in row)
                groups[c,b,key,den].append((i,pc/qc))
    return groups

def compressed(N):
    powers=[D**i for i in range(N+1)]
    @lru_cache(None)
    def den(r):
        q=polys(r)
        j=next(i for i,a in enumerate(q)if a)
        assert j<=5
        h=L/q[j]
        terms=[a*powers[i]/q[j]for i,a in enumerate(q[j:N+j+1])]
        return 5-j,h,terms
    for (col,order,num,q),rows in grouped().items():
        s,h,b=den(q)
        p=polys(num)
        if s+next(j for j,a in enumerate(p)if a)>N:continue
        A=[P()]*s
        for j in range(N+1-s):
            y=p[j]*h*powers[s+j]if j<len(p)else P()
            for l in range(1,min(j+1,len(b))):
                if b[l]:y-=b[l]*A[s+j-l]
            A.append(y)
        yield col,order,rows,A

def output(nmax,side=0):
    N=nmax+5
    src=pure(side,N)
    acc=[defaultdict(P)for m in range(N+1)]
    for col,order,terms,A in compressed(N):
        s=next((i for i,p in enumerate(A)if p),N+1)
        for l in range(N+1-s):
            group=defaultdict(P)
            for i,q in terms:
                for key,x in src[i][l].items():group[key]+=x*q
            for key,x in group.items():
                if x:
                    target=(col,order,*key)
                    for r in range(s,N+1-l):
                        if A[r]:acc[r+l][target]+=A[r]*x
    return [{k:v for k,v in g.items()if v}for g in acc]
