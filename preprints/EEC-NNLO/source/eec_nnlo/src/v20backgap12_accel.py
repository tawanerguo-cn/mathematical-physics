"""Projective moments on smooth active cubes. Keep row powers in the integral weights."""
from v20backgap12_quad import *
from v20backgap12_mirror import residual
from functools import lru_cache
import gc
@cache
def power(n,d,i,k,dtype):
    return broadcast(np.asarray(nodes(n)[0]**k,dtype=dtype),i,d)
def values(pol,n,nd,dtype):
    a=0
    for p,c in pol:
        term=c
        for l,e in enumerate(p):
            if e:term=term*power(n,nd,l,e,dtype)
        a=a+term
    return a
def fastkernel(lead,raw,n,use64=False):
    d=len(lead[0][0][0])
    if d<2:return evaluate(lead,raw,None,n)
    dtype=np.float64 if use64 else ft
    h=[values(s,n,d,dtype)for s in lead]
    g=2*np.log(h[0])-3*np.log(h[1])
    inv=[]
    for p in h:inv.append(1/p)
    @lru_cache(120)
    def f(i,k):
        return (inv[i]if k==1 else h[i]if k==-1 else f(i,k-1)*inv[i]if k>1 else f(i,k+1)*h[i])
    @lru_cache(24)
    def matrix(p,t):
        a=g**t if t else 1
        for i,v in enumerate(p):
            if v:a=a*f(i,v)
        return np.broadcast_to(a,(n,)*d)
    @lru_cache(300)
    def wt0(j,k):
        return weights(n,j,k).astype(dtype,copy=False)
    @lru_cache(150)
    def dot(p,t,w):
        if not w:return matrix(p,t)
        a=dot(p,t,w[:-1])
        return a@wt0(*w[-1])
    out=defaultdict(ft)
    for (c,l,p,e,u,t),a in sorted(raw.items(),key=lambda x:(x[0][2],x[0][-1],x[0][3][::-1])):
        if t and np.ndim(g)==0 and g==0:continue
        out[c,l]+=num(a)*dot(p,t,tuple(zip(e[::-1],u[::-1])))

    matrix.cache_clear();f.cache_clear();dot.cache_clear();wt0.cache_clear()
    return out
def calculate(g,f,z,grids):
    sec=Sector(g,f,z);res=np.zeros((len(grids),7,8-z),ft)
    timings=np.zeros(3)
    details=Counter()
    for J,adj,ids in sec.faces():
        for A,det in adj:
            t=time.monotonic()
            chart=Chart(sec,J,A,det)
            src=chart.collect(ids)
            timings[0]+=time.monotonic()-t
            if not src:continue
            t=time.monotonic()
            raw=chart.compress(src)
            timings[1]+=time.monotonic()-t
            if not raw:continue
            details[str(len(A))]+=len(raw)
            t=time.monotonic()
            for h,level in enumerate(grids):
                k=len(A)
                n=level if k<=2 else (
                  max(10,min(28,level*3//4)) if k==3 else
                  max(7,min(18,level//2)) if k==4 else
                  max(6,min(12,level//3)) )
                y=fastkernel(chart.lead,raw,n,k>=4)
                for (c,j),v in y.items():res[h,c,j-z+7]+=v
            timings[2]+=time.monotonic()-t
    return finish(res),dict(times=timings.tolist(),terms=dict(details))
def produce(k,z,grids,keys=None,prefix='fast'):
    path=results/f'v20backgap12_{prefix}_{k}_{z}_{"_".join(map(str,grids))}.json'
    obj=json.loads(path.read_text(encoding='utf8'))if path.exists()else {}
    t0=time.monotonic()
    for name,f,g in residual(k,keys):
        if name in obj:continue
        t=time.monotonic();y,l=calculate(g,f,z,grids)
        print(name,round(time.monotonic()-t,2),'total',round(time.monotonic()-t0,1),
              np.round(l['times'],1),'terms',l['terms'],'val',np.round(y[-1,:,-1].astype(float),5),'gap',max(abs(y[0]-y[-1]).ravel()),flush=True)

        obj[name]=dict(config=dict(k=k,z=z,orders=grids),details=l,values=y.astype(float).tolist())
        path.write_text(json.dumps(obj,indent=1,allow_nan=False)+'\n',encoding='utf8')
    if obj:print('done',len(obj),flush=True)
if __name__=='__main__':
    install(870)
    produce(int(sys.argv[1]),int(sys.argv[2]),[int(x)for x in sys.argv[3].split(',')],sys.argv[4:])
