"""Multigraded adjoint form of the coincident Laurent recursion, summing equal states."""
from v20backrv_five import *
def adjoint(f,V,d,J,rows,n=0,k=5,high=None):
    t,R,cols,base,first,get,B,P0=prepare(f,V,d,J,{m for c,j,m,v,h,q in rows},n)
    z=R.constant(0);rate=tuple(-x for x in f.rate)
    steps=get.moves
    result=defaultdict(dict)
    den=f.normalizer
    @lru_cache(None)
    def scale(m):return Q((-1)**sum(m)*prod(factorial(i) for i in m),den)
    @lru_cache(None)
    def shift(v,h):
        a=(0,)*(f.n-len(v))+v
        p=R.from_dict({tuple(a[j]for j in cols):1})
        return tuple(map(int,np.array(t)-V@a+B*h)),P0[:-1]+(P0[-1]-h,),p
    def acc(A,u,v):
        if not v:return
        if u in A:A[u]=A[u]+v
        else:A[u]=v
    level=defaultdict(dict)
    for c,j,m,v,h,q in rows:
        u,P,p=shift(v,h);cap=d-k if high is None else high.get((c,j,m,v,h),0)
        acc(level[sum(m),sum(u)],(c,j,m,u,P,cap),p*(q*scale(m)))
    while level:
        cur=max(level)
        table=level.pop(cur)
        for (c,j,m,u,P,cap),a in table.items():
            if not a:continue
            if not any(m)and not any(u):
                acc(result[c,j],P,a)
                continue
            for i,m1,u1,w in steps(m,u):
                if not P[i]and cap==j:continue
                reduced=P[:i]+(P[i]-1,)+P[i+1:]
                S=level[sum(m1),sum(u1)]
                a0=a*w
                if P[i]:acc(S,(c,j,m1,u1,reduced,cap),a0*P[i])
                if j<cap:acc(S,(c,j+1,m1,u1,reduced,cap),a0*rate[i])
    final={}
    for row,part in result.items():
        active={k:v for k,v in part.items()if v}
        if not active:continue
        low=tuple(min(*v,0)for v in zip(*active))
        pol=z
        for powers,a in active.items():
            for A,j,l in zip(first,powers,low):
                if j>l:a=a*A**(j-l)
            pol=pol+a
        if pol:final[row]=(pol*base,low)
    steps.cache_clear();shift.cache_clear()
    return cols,first,final
def job(a,b,check=False):
    import v20backrv_five as h
    h.project=adjoint
    h.target=lambda a,b:filename('adj_%s_%s.jsonl.gz'%(a,b))
    h.prepare5(a,b)
    if check:
        assert gzip.decompress(h.target(a,b).read_bytes())==gzip.decompress(target(a,b).read_bytes())
if __name__=='__main__':
    guard(890)
    a,b,*rest=map(int,sys.argv[1:]);job(a,b,bool(rest))
