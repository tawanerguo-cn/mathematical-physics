"""260-state b-linear triangular transport of the W periods on each end chart."""
from v20rfseven_guard import install,usage
if __name__=='__main__':install(930)
from v20backuv_wchart import *
from v20backuv_source import roots
from v20backpole_anchor import matrix,seed,SEEDFILE,MATFILE,GAUSS
from hashlib import sha256
@lru_cache(None)
def inputs():
    files=[SEEDFILE,MATFILE,GAUSS]+[ROOT/f'results/v20fourw_t{i}.json.gz'for i in range(6)]
    return {p.name:sha256(p.read_bytes()).hexdigest()for p in files}

@lru_cache(None)
def dlog(c,rev,t,N):
    # Coefficients at order 0 in dlog r and at order 0..N in dlog e.
    v=defaultdict(Q)
    g=[P()for _ in range(N+1)]
    for sign,(i,p)in zip((1,-1),pull(c,rev,t)):
        for a,k in roots(c,p[0]):v[a]+=sign*k
        h=[exact(x*D[c]**j,p[0])for j,x in enumerate(p[:N+1])]
        A=[P([i])]
        for n in range(1,N+1):
            z=h[n]*n if n<len(h)else P()
            for l in range(1,min(n,len(h))):z-=h[l]*A[n-l]
            A.append(z)
        for n,r in enumerate(A):g[n]+=sign*r
    return v,g
def ops(c,rev,j,N):
    a=defaultdict(Q)
    h=defaultdict(P)
    for i,l,p,s in matrix(j):
        u,v=dlog(c,rev,p,N)
        for k,q in u.items():
            if q:a[i,l,k]+=Q(s)*q
        for d,r in enumerate(v):
            if r:h[i,l,d]+=Q(s)*r
    return [(i,l,t,q)for (i,l,t),q in a.items()if q],[(i,l,n,q)for (i,l,n),q in h.items()if q]
def zeros(N):
    return [[defaultdict(P)for _ in range(N+1)]for _ in range(260)]
def freeze(V):
    return [[{k:p for k,p in t.items()if p}for t in u]for u in V]
def pure(c,rev,j,N,B=3,check=True):
    a,h=ops(c,rev,j,N)
    S=seed(c,j,rev)
    st=[]
    for b in range(B+1):
        v=zeros(N)
        for (bb,i,s),q in S.items():
            if bb==b:v[i][0][0,(),s]+=P([q])
        if b:
            p=st[-1]
            for i,l,t,q in a:
                for (k,w,s),r in p[l][0].items():
                    if not k:v[i][0][0,(t,)+w,s]+=q*r
            for i,l,n,q in h:
                for (k,w,s),r in p[l][0].items():
                    if not n:v[i][0][k+1,w,s]+=q*r/Q(k+1)
                    else:v[i][n][k,w,s]+=q*r
                for m in range(1,N-n+1):
                    for key,r in p[l][m].items():v[i][n+m][key]+=q*r
            if check:
                # At e=0 the two logarithmic equations must commute on the physical seed.
                test=[defaultdict(P)for _ in range(260)]
                for i,l,t,q in a:
                    for (k,w,s),r in p[l][0].items():
                        if k:test[i][k,(t,)+w,s]+=q*r
                for i in range(260):
                    for key,r in v[i][0].items():
                        if key[0] and key[1]:test[i][key]-=r
                    assert not any(test[i].values()),(c,rev,j,b,i)
            for row in v:
                for n in range(1,N+1):
                    y=row[n]
                    for k,w,s in list(y):
                        for l in range(k):y.setdefault((l,w,s),P())
                    for k,w,s in sorted(y,reverse=True):
                        if (k+1,w,s)in y:y[k,w,s]-=(k+1)*y[k+1,w,s]
                        y[k,w,s]/=Q(n)
        st.append(freeze(v))
    return st
def branch(c,rev,j,B=3,nmax=0,show=False):
    start=monotonic()
    N=nmax*(2 if c=='L'else 1)-MIN[c]
    source=get_weights(c,rev,j,B,nmax)
    v=pure(c,rev,j,N,B)
    if show:print('transport',c,rev,j,round(monotonic()-start,3),usage(),flush=True)
    acc=[defaultdict(P)for _ in range(N+1)]
    for col,b,i,m,A in source:
        for d in range(B-b+1):
            for l in range(N-m+1):
                for (k,w,s),q in v[d][i][l].items():
                    for r in range(N-m-l+1):
                        if A[r]:acc[m+l+r][col,b+d,k,w,s]+=A[r]*q
    out={h+MIN[c]:{k:x for k,x in row.items()if x} for h,row in enumerate(acc)}
    if show:
        print('source',c,rev,j,round(monotonic()-start,3),usage(),{n:len(u)for n,u in out.items()},
            sorted(set(k[-1]for u in out.values()for k in u)),flush=True)
    return out
def store(c,rev,j,B=3,nmax=0,show=False):
    out=branch(c,rev,j,B,nmax,show)
    path=WORK/f'P{c}{int(rev)}_{j}_{B}_{nmax}.gz'
    data=[ [n,*k,list(map(str,t.coeffs()))]for n,v in out.items()for k,t in v.items()]
    record=dict(sources=inputs(),rows=data)
    path.write_bytes(gzip.compress(json.dumps(record,separators=(',',':')).encode(),mtime=0))
    return out
def read(c,rev,j,B=3,nmax=0):
    path=WORK/f'P{c}{int(rev)}_{j}_{B}_{nmax}.gz'
    record=json.loads(gzip.decompress(path.read_bytes()))
    if not isinstance(record,dict) or record['sources']!=inputs():
        raise ValueError('Recompute chart sources because W input data changed')
    data=record['rows']
    v=defaultdict(dict)
    for n,a,b,k,w,s,q in data:v[n][a,b,k,tuple(w),s]=P([Q(t)for t in q])
    return v
if __name__=='__main__':
    for label in sys.argv[1:]or ['L','H','B']:
        for rev in (False,True):
            for j in J:
                if len(label)>1 and str(j)!=label[1]:continue
                store(label[0],rev,j,show=True)
