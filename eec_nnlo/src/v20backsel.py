"""Simultaneous support of resonance faces for RR at alpha=2."""
from v20backface import *
from v20mfan import one
from v16geom import factors

def load(name):
    return json.loads((results/('v20'+name+'.json')).read_text(encoding='utf8'))
def data(cut,n=0,k=5):
    a=load('backface_%s_%d_%d'%(cut,n,k))
    g=dict(a['inputs'])
    for i,((e,M,V),src,(L,S)) in enumerate(zip(geometries('mellin',cut),getlines(cut),degrees(cut),strict=True)):
        if i in g:yield i,e,M,np.array(V),np.array(L),np.array(S),src[-1],g[i]
def source_rr(e):
    d=3+len(set(e))
    J=[]
    for P in map(one,factors(e)):
        D=defaultdict(list)
        for m,c in P.terms():
            D[tuple(map(int,m[d:-1]))].append((tuple(map(int,m[:d])),int(c)))
        J.append({x:(np.array([u for u,c in v],dtype=np.int64),[c for u,c in v])for x,v in D.items()})
    return J
def support(e,V,raw,g,n=0,k=5,detail=False):
    m0=(0,)*10;J=source_rr(e)
    # v_1+...+v_r gives an additional sharp necessary test.
    tests=np.vstack([V]+[V[r].sum(0)for d,r in g])
    h=tests.shape[0]
    B=np.stack([(tests@j[m0][0].T).min(1)for j in J],axis=1)
    base=tests@np.array([1,1,3+n]+[e.count(i)for i in sorted(set(e))])-B@[1,3,-2,3]
    A={}
    for s in (2,3):
        for x,(p,c)in J[s].items():
            if x==m0:continue
            v=(tests@p.T).min(1)-B[:,s]
            A[x]=np.minimum(A[x],v)if x in A else v
    @lru_cache(None)
    def dp(m):
        if not any(m):return np.zeros(h,dtype=np.int64)
        j=next(i for i,t in enumerate(m)if t)
        return np.minimum.reduce([dp(tuple(a-b for a,b in zip(m,x)))+v
                   for x,v in A.items() if x[j]and all(a>=b for a,b in zip(m,x))])
    mlist=sorted({m for c,j,m,p,q in raw})
    U=np.transpose(np.stack([base+dp(tuple(map(int,m)))for m in mlist]))
    M={m:i for i,m in enumerate(mlist)}
    out=[]
    for a,(d,r)in enumerate(g):
        ids=np.flatnonzero((U[r+[len(V)+a]]<=0).all(0))
        if not len(ids):continue
        ms={mlist[j]for j in ids}
        order={m:0 for m in ms}
        sel=[i for i,(c,j,m,p,q)in enumerate(raw)if m in ms and j<=d-k]
        if sel:out.append([d,r,sel])
    return (out,J,U,M)if detail else out
def profile(n=0,k=5):
    summary=Counter();rc=Counter();sig=Counter();ct=Counter();rows={};total=0
    t=time.perf_counter()
    for count,(i,e,M,V,L,S,raw,g) in enumerate(data('RR',n,k)):
        a=support(e,V,raw,g,n,k)
        if a:rows[i]=a
        for d,r,js in a:
            sig[len(V[0]),d,len(r)]+=1
            summary[len(V[0]),d]+=1
            ct[len(V[0]),d]+=len(js)
            for j in js:rc[d,raw[j][0],raw[j][1]]+=1
        if count%50==49:print(count+1,i,summary,ct,time.perf_counter()-t,flush=True)
    print(len(rows),summary,ct,sig,rc,flush=True)
    out=dict(n=n,k=k,faces=sum(summary.values()),records=sum(ct.values()),rows=rows)
    (results/('v20backsel_%d_%d.json'%(n,k))).write_text(json.dumps(out,separators=(',',':'))+'\n',encoding='utf8')
if __name__=='__main__':profile(*map(int,sys.argv[1:]))
