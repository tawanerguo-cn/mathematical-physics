"""Exact bare RV backward-face incidence in the Mellin fan."""
from v20backface import *
from v20rfguard import guard
from v20mellin import mfamily
from v20input import save_lines,Q
from functools import lru_cache
from itertools import islice
import gc
import psutil

def filename(a):
    return results/('v20backrv_'+a)
def candidates(n=0,k=5):
    t=time.perf_counter()
    answer=[];tally=Counter()
    for i,((e,M,V),(L,s)) in enumerate(zip(geometries('mellin','RV'),degrees('RV'),strict=True)):
        V=np.array(V);w=V[:,1];L=np.array(L)+n*w
        if np.sum(L<=0)<k or not np.any((L<=0)&(w<0)):continue
        p=base('RV',e,M)
        fs=faces(V,p,L,s,k,1)
        for d,r in fs:tally[V.shape[1],d,len(r)]+=1
        if fs:answer.append([i,sorted(fs)])
        if i%100==99:print(i+1,len(answer),sum(tally.values()),time.perf_counter()-t,flush=True)
    print('RV',len(answer),sorted(tally.items()),flush=True)
    out=dict(cut='RV',n=n,threshold=k,count=sum(tally.values()),inputs=answer)
    filename('face.json').write_text(json.dumps(out,separators=(',',':'))+'\n',encoding='utf8')

def source(f):
    return [{m:(np.array([tuple(map(int,a[:-1]))for a,c in p.terms()],dtype=np.int64),
                  [int(c)for a,c in p.terms()])for m,p in P.items()}for P in f.s]
def tests(f,V,g,J):
    rays=sorted({j for d,r in g for j in r});idx={i:j for j,i in enumerate(rays)}
    U=np.vstack([V[rays]]+[V[r].sum(0)for d,r in g])
    H=np.stack([(U@P[f.zero][0].T).min(1)for P in J],axis=1)
    base=U@f.base-H@f.power
    A={}
    for j,m in f.DK:
        v=(U@J[j][m][0].T).min(1)-H[:,j]
        A[m]=np.minimum(A[m],v)if m in A else v
    @lru_cache(None)
    def cost(m):
        if not any(m):return np.zeros(len(U),dtype=np.int64)
        j=next(i for i,t in enumerate(m) if t)
        return np.minimum.reduce([cost(tuple(a-b for a,b in zip(m,x)))+v for x,v in A.items()
                       if x[j] and all(a>=b for a,b in zip(m,x))])
    masks=[([idx[j]for j in r],len(rays)+a)for a,(d,r)in enumerate(g)]
    return base,np.hstack([U[:,-len(f.M):],-H[:,4:]]),cost,masks

def filtered(i,g,k=5):
    f,V=mfamily('RV',i)
    base,B,cost,masks=tests(f,V,g,source(f))
    total=0;use=0;out=defaultdict(list)
    top=max(d for d,r in g)-k
    for col in sorted(set(row[-1]for row in f.rows)):
        gen=(r for r in f.loop_terms(col)if r[1]<=top)
        while True:
            raw=list(islice(gen,3000))
            if not raw:break
            total+=len(raw)
            M=dict.fromkeys(m for c,j,m,v,d,w in raw)
            ids={m:u for u,m in enumerate(M)}
            C=np.stack([cost(m)for m in M])
            layers=np.array([j for c,j,m,v,d,w in raw])
            A=(C[[ids[m]for c,j,m,v,d,w in raw]]+base+np.array([v+(d,)for c,j,m,v,d,w in raw])@B.T).T.copy()
            for b,((d,r),(z,a)) in enumerate(zip(g,masks)):
                sel=np.flatnonzero((A[a]<=0)&(layers<=d-k))
                if not len(sel):continue
                sel=sel[np.all(A[np.ix_(z,sel)]<=0,axis=0)]
                if len(sel):
                    use+=len(sel)
                    out[b].extend(raw[u]for u in sel)
    cost.cache_clear()
    return total,use,out
def path(a,b):
    return filename('sel_%s_%s.jsonl.gz'%(a,b))
def profile(a=0,b=1016,k=5,h=5,show=False):
    first=time.perf_counter();p=psutil.Process()
    obj=json.loads(filename('face.json').read_text(encoding='utf8'))
    counts=Counter();raw=Counter();ct=0;nr=0
    def rows():
        nonlocal ct,nr
        for i,g in obj['inputs']:
            if not a<=i<b:continue
            g=[(d,r)for d,r in g if d>=h]
            if not g:continue
            t,u,out=filtered(i,g,k)
            nr+=t;ct+=1
            for v in sorted(out):
                d,r=g[v]
                counts[d]+=1;raw[d]+=len(out[v])
                yield [i,d,r,[[c,j,m,x,l,str(w)]for c,j,m,x,l,w in out[v]]]
            del out
            if ct%10==0:gc.collect()
            if show or ct%20==0:
                print(i,t,u,dict(counts),dict(raw),round(time.perf_counter()-first,2),p.memory_info().rss>>20,flush=True)
    save_lines(path(a,b) if h==k==5 else filename('debug_%s_%s_%s.gz'%(a,b,h)),rows())
    print('finished',ct,nr,counts,raw,round(time.perf_counter()-first,2),flush=True)
def read(i=0,j=1016):
    with gzip.open(path(i,j),'rt',encoding='utf8')as fp:
        for line in fp:
            n,d,r,R=json.loads(line)
            yield n,d,r,[(c,l,tuple(m),tuple(v),a,Q(w))for c,l,m,v,a,w in R]
if __name__=='__main__':
    guard(890)
    if 'faces'in sys.argv:candidates()
    else:profile(*map(int,sys.argv[1:]))
