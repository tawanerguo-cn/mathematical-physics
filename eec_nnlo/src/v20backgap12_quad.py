"""Interpolatory finite-part moments on the active axes of a toric chart."""
from v20backgap12_high import *
from functools import cached_property
from mpmath import mp
ft=np.longdouble
def num(q):
    if q==0:return ft(0)
    return ft(int(q.numerator))/ft(int(q.denominator))
@cache
def cheb(m):
    if m==0:return (1,)
    if m==1:return (-1,2)
    a=cheb(m-1);b=cheb(m-2)
    return tuple(u*4-v*2-w for u,v,w in zip((0,*a),(*a,0),(*b,0,0)))
@cache
def wt(m,e,n):
    return num(sum((Q(k*(-1)**n,(j+e)**(n+1)) for j,k in enumerate(cheb(m))if j+e),Q(0)))
@cache
def nodes(n):
    u=np.arange(n,dtype=ft)
    theta=np.arccos(ft(-1))*(u+ft('.5'))/n
    A=(1+np.cos(theta))/2
    C=2*np.cos(u[:,None]*theta[None,:])/n;C[0]/=2
    return A,C
@cache
def weights(n,e,m):
    return np.array([wt(j,e,m)for j in range(n)])@nodes(n)[1]
def norm(h):
    return h if isinstance(h,np.ndarray)else ft(h)
def broadcast(x,i,n):
    return x.reshape((1,)*i+(-1,)+(1,)*(n-i-1))
def bigpoly(terms,n,nd):
    out=ft(0)
    for p,k in terms:
        y=ft(k)
        for i,m in enumerate(p):
            if m:y=y*broadcast(nodes(n)[0]**m,i,nd)
        out=out+y
    return out
def evaluate(lead,raw,z,n):
    nd=len(lead[0][0][0])
    if not raw:return {}
    Y=defaultdict(ft)
    if not nd:
        for (c,j,p,e,l,t),q in raw.items():
            assert not any(p)
            if t:continue
            Y[c,j]+=num(q)
        return Y

    H=[bigpoly(g,n,nd)for g in lead]
    G=2*np.log(H[0])-3*np.log(H[1])
    @lru_cache(24)
    def mat(p,t):
        r=G**t if t else ft(1)
        for x,a in zip(H,p):
            if a:r=r*x**(-a)
        return np.broadcast_to(r,(n,)*nd)
    @lru_cache(80)
    def tail(p,t,d,w):
        if not d:return mat(p,t)
        a=tail(p,t,d[:-1],w[:-1])
        return a@weights(n,d[-1],w[-1])
    for (c,j,p,e,l,t),q in sorted(raw.items(),key=lambda x:(x[0][2],x[0][-1],x[0][3][::-1])):
        if t and np.ndim(G)==0 and not G:continue
        a=tail(p,t,e[::-1],l[::-1])
        Y[c,j]+=num(q)*a
    mat.cache_clear();tail.cache_clear()
    return Y
def once(g,f,z,grids):
    sec=Sector(g,f,z)
    res=np.zeros((len(grids),7,8-z),ft)
    cuts=terms=0;small=99;dmax=0
    for J,adj,ids in sec.faces():
        for A,det in adj:
            chart=Chart(sec,J,A,det)
            m=chart.collect(ids)
            if not m:continue
            raw=chart.compress(m)
            if not raw:continue
            cuts+=1;terms+=len(raw)
            small=min(small,min(min(a[3],default=0)for a in raw))
            dmax=max(dmax,len(A))
            for k,n in enumerate(grids):
                if len(A)>=4:n=max(6,int(n*3/5))
                y=evaluate(chart.lead,raw,z,n)
                for (c,j),v in y.items():res[k,c,j-z+7]+=v
    return res,dict(cuts=cuts,terms=terms,low=small,top=dmax)

@cache
def gammaexp(n):
    with mp.workdps(45):
        a=[mp.mpf(1)]
        for k in range(1,n):
            a.append(sum(2**j*mp.zeta(j)*a[k-j]for j in range(2,k+1))/k)
        return np.array([ft(str(x))for x in a])
def finish(r):
    y=np.zeros_like(r)
    for j,v in enumerate(gammaexp(r.shape[-1])):
        y[...,j:]+=r[...,:r.shape[-1]-j]*v
    return y
def process(k,z,grids,keys=None,mirror=False):
    path=results/f'v20backgap12_{"mix" if mirror else "quad"}_{k}_{z}_{"_".join(map(str,grids))}.json'
    obj=json.loads(path.read_text(encoding='utf8'))if path.exists()else {}
    t0=time.monotonic()
    from v20backgap12_mirror import residual
    for name,f,g in (residual if mirror else data)(k,keys):
        if name in obj:continue
        t=time.monotonic();x,l=once(g,f,z,grids);y=finish(x)
        print(name,'sec',round(time.monotonic()-t,1),'total',round(time.monotonic()-t0,1),l,'val',
              np.round(y[-1,:,-1].astype(float),6),'gap',max(abs(y[0]-y[-1]).ravel()),flush=True)
        obj[name]=dict(config=dict(k=k,z=z,orders=grids),details=l,values=y.astype(float).tolist())
        path.write_text(json.dumps(obj,indent=1,allow_nan=False)+'\n',encoding='utf8')
    total=sum(np.array(m['values']) for m in obj.values())
    print('total',len(obj),total[-1],flush=True)
if __name__=='__main__':
    install(850)
    process(int(sys.argv[1]),int(sys.argv[2]),[int(x)for x in sys.argv[3].split(',')],
            [q for q in sys.argv[4:]if q!='mirror'],'mirror'in sys.argv[4:])
