"""Bare RV simultaneous facet Laurent coefficients using the RR differential recursion.
The additional loop Schwinger parameters shift the target and the power of H.
"""
from v20backrv_faces import *
from v20backjet import pivots,plus,minus,le,poly,readpoly,Ctx,prod,factorial
from v20kernel import colors
zero=(0,)*6
def prepare(f,V,d,J,mset,n):
    n1=V.shape[1]
    p,residual=pivots(V,d)
    u0=(1,3+n)+f.base[2:]
    P0=tuple(-x for x in f.power); P1=tuple(-x for x in f.rate)
    N0=np.array(u0)
    pieces=[]
    target=-V@N0
    R=Ctx.get(tuple('t'+str(j)for j in residual))
    ones=R.constant(1)
    base=R.from_dict({tuple(u0[j]for j in residual):1})
    s0=(0,)*len(V)
    for j,table in enumerate(J):
        B=(V@table[zero][0].T).min(1)
        target-=P0[j]*B
        pol={}
        for m,(P,co)in table.items():
            if not any(le(m,a)for a in mset):continue
            grades=(V@P.T).T-B
            tab=defaultdict(Counter)
            for h,r,x in zip(grades.tolist(),P[:,residual].tolist(),co,strict=True):
                tab[tuple(h)][tuple(r)]+=x
            pol[m]={r:R.from_dict(dict(x))for r,x in tab.items()}
        pieces.append(pol)
    first=[j[zero][s0]for j in pieces]
    inc=[[(s,y)for s,y in x[zero].items()if any(s)]for x in pieces]
    nonempty={s for table in pieces for s in table if any(s)}
    active={a:[(i,r,y)for i,t in enumerate(pieces)for r,y in t.get(a,{}).items()]for a in nonempty}
    @lru_cache(None)
    def floor(m):
        if not any(m):return s0
        j=next(i for i,t in enumerate(m)if t)
        vals=[plus(floor(minus(m,a)),r)for a,T in active.items()if a[j]and le(a,m)for i,r,y in T]
        return tuple(map(min,zip(*vals)))
    @lru_cache(None)
    def steps(m,t):
        if any(m):
            if not le(floor(m),t):return []
            j=next(i for i,b in enumerate(m)if b)
            result=[]
            for a,term in active.items():
                if a[j]and le(a,m):
                    left=minus(m,a);lim=minus(t,floor(left))
                    u=Q(a[j],m[j])
                    result.extend((i,left,minus(t,r),y*u)for i,r,y in term if le(r,lim))
            return result
        if any(s<0 for s in t):return []
        j=next(i for i,b in enumerate(t)if b)
        return [(i,zero,minus(t,s),y*Q(s[j],t[j]))for i,ls in enumerate(inc)
               for s,y in ls if s[j]and le(s,t)]
    @lru_cache(None)
    def get(m,t,power,border):
        if not any(m)and not any(t):
            return {(power,0):ones}
        ans={}
        for i,m1,t1,poly in steps(m,t):
            q=power[i]
            if not q and border==0:continue
            reduced=power[:i]+(q-1,)+power[i+1:]
            for (r,j),value in get(m1,t1,reduced,border-int(not q)).items():
                y=value*poly
                if q:
                    key=r,j;v=y*q
                    if key in ans:ans[key]=ans[key]+v
                    else:ans[key]=v
                if j<border:
                    key=r,j+1;v=y*P1[i]
                    if key in ans:ans[key]=ans[key]+v
                    else:ans[key]=v
        return {k:x for k,x in ans.items()if x}
    get.moves=steps
    return (tuple(map(int,target)),R,residual,base,first,get,B,P0)

def project(f,V,d,J,rows,n=0,k=5,high=None):
    t,R,cols,base,first,get,B,P0=prepare(f,V,d,J,{m for c,j,m,v,h,q in rows},n)
    z=R.constant(0)
    result=defaultdict(dict)
    den=f.normalizer
    @lru_cache(None)
    def scale(m):return Q((-1)**sum(m)*prod(factorial(i) for i in m),den)
    @lru_cache(None)
    def shift(v,h):
        a=(0,)*(f.n-len(v))+v
        p=R.from_dict({tuple(a[j]for j in cols):1})
        return tuple(map(int,np.array(t)-V@a+B*h)),P0[:-1]+(P0[-1]-h,),p
    for c,j,m,v,h,q in rows:
        u,P,p=shift(v,h)
        w=q*scale(m)
        cap=d-k if high is None else high.get((c,j,m,v,h),0)
        for (power,b),t0 in get(m,u,P,cap-j).items():
            r=result[c,b+j];r[power]=r.get(power,z)+w*t0*p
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
        if not pol:continue
        final[row]=(pol*base,low)
    get.cache_clear();shift.cache_clear()
    return cols,first,final
def single(i,d,r,rows,j=0,k=5):
    f,V=mfamily('RV',i)
    cols,first,res=project(f,V[r],d,source(f),rows,j,k)
    print(i,d,r,cols,len(rows),res)
def execute(a=0,b=1016,lo=5,hi=8,show=False):
    first=time.perf_counter();p=psutil.Process()
    counts=Counter();vals=Counter();ct=0;prev=None;keep=[]
    for i,d,r,rows in read(a,b):
        if not lo<=d<=hi:continue
        if prev!=i:
            f,V=mfamily('RV',i)
            J=source(f);prev=i
            gc.collect()
        cols,init,A=project(f,V[r],d,J,rows)
        counts[d,min([j for c,j in A]or[99])]+=1
        if A:
            for c,j in A:vals[d,c,j]+=1
            keep.append(dict(i=i,d=d,r=r,cols=cols,init=list(map(poly,init)),rows=[
                [c,j,poly(P),Q]for (c,j),(P,Q) in sorted(A.items())]))
        ct+=1
        if show or ct%200==0:
            print(ct,i,counts,round(time.perf_counter()-first,2),p.memory_info().rss>>20,flush=True)
    print('finished',ct,counts,vals,round(time.perf_counter()-first,2),flush=True)
    x=dict(classes=ct,dmin=lo,dmax=hi,lo=a,hi=b,rows=keep)
    filename('jet_%s_%s_%s_%s.json.gz'%(a,b,lo,hi)).write_bytes(gzip.compress(
         json.dumps(x,separators=(',',':')).encode(),compresslevel=5,mtime=0))
if __name__=='__main__':
    guard(890)
    execute(*map(int,sys.argv[1:]))
