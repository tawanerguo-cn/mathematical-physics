"""Coincident Mellin residues in RR. All rays of each normal cone are tested."""
from v20backsel import *
from flint import fmpq as Q,fmpq_mpoly_ctx as Ctx,fmpz_mat
from math import factorial,prod
from pathlib import Path
import gc
from operator import add,sub
from functools import lru_cache
zero=(0,)*10
P0=(-1,-3,2,-3)
P1=(-3,-4,1,-2)
def pivots(V,d):
    n=V.shape[1]
    reduced,den,rank=fmpz_mat(V.tolist()).rref()
    assert rank==d
    M=[next(j for j in range(n)if reduced[i,j])for i in range(d)]
    return M,[i for i in range(n)if i not in M]
def tokey(t):return tuple(int(x) for x in t)
def plus(a,b):return tuple(map(add,a,b))
def minus(a,b):return tuple(map(sub,a,b))
def le(a,b):return all(x<=y for x,y in zip(a,b))
def prepare(e,V,d,J,mset,n):
    n1=V.shape[1]
    p,residual=pivots(V,d)
    u0=(1,1,3+n)+tuple(e.count(j)for j in sorted(set(e)))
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
    return (tuple(map(int,target)),R,residual,base,first,get)
def project(e,V,d,J,rows,n=0,k=5):
    # Degree d-k of the ordinary b numerator is sufficient before expanding the common units.
    orders={m:tuple(map(int,m))for c,j,m,p,q in rows}
    t,R,cols,base,first,get=prepare(e,V,d,J,orders.values(),n)
    z=R.constant(0)
    result=defaultdict(dict)
    den=prod(factorial(e.count(i)-1)for i in set(e))
    for c,j,m,p,q in rows:
        a=orders[m]
        w=Q(p,q*den)*(-1)**sum(a)*prod(factorial(i)for i in a)
        for (power,b),f in get(a,t,P0,d-k-j).items():
            r=result[c,b+j];r[power]=r.get(power,z)+w*f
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
        denom=R.constant(1)
        for A,l in zip(first,low):
            if l:denom=denom*A**(-l)
        pol=pol*base
        factor=denom.gcd(pol)
        final[row]=(pol//factor,denom//factor)
    get.cache_clear()
    return cols,first,final
def poly(A):
    return sorted([[list(map(int,v)),int(u.p),int(u.q)]for v,u in A.terms()])
def readpoly(R,q):
    return R.from_dict({tuple(v):Q(a,b)for v,a,b in q})
def execute(n=0,k=5,dmax=6,dmin=5,lo=0,hi=630,save=True):
    a={int(i):g for i,g in load('backsel_%d_%d'%(n,k))['rows'].items()if lo<=int(i)<hi}
    total=Counter();dims=Counter();out=[];ct=0;terms=0;tm=time.perf_counter()
    name='v20backjet_%d_%d_%d_%d_%d_%d.jsonl.gz'%(n,k,dmin,dmax,lo,hi)
    batch=(n,k,dmin,dmax)==(0,5,6,6)
    if save and not batch:stream=gzip.GzipFile(results/name,'wb',compresslevel=3,mtime=0)
    for i,e,M,V,L,S,raw,g in data('RR',n,k):
        if i not in a:continue
        ag=[v for v in a[i]if dmin<=v[0]<=dmax]
        orders={}
        if dmin==dmax==5:
            extra=[(set(r),j)for d,r,j in a[i]if d==6]
            keep={tuple(r):set(j)for d,r,j in ag}
            for d,r in g:
                if d!=5:continue
                for R,j in extra:
                    if R.issuperset(r):
                        keep.setdefault(tuple(r),set()).update(j)
                        orders[tuple(r)]=1
            ag=[(5,list(r),sorted(ids))for r,ids in sorted(keep.items())]
        if not ag:continue
        J=source_rr(e)
        ct+=1
        for d,r,ids in ag:
            cols,first,b=project(e,V[r],d,J,[raw[j]for j in ids],n,k-orders.get(tuple(r),0))
            dims[d,min([o for c,o in b]or [99])]+=1
            if b:
                for (c,j),(num,den)in b.items():
                    total[d,c,j]+=1;terms+=len(num)
                record=dict(i=i,d=d,r=r,cols=cols,order=orders.get(tuple(r),d-k),init=list(map(poly,first)),
                         rows=[[c,j,poly(u),poly(y)]for (c,j),(u,y)in sorted(b.items())])
                if batch:record.pop('order')
                if save and not batch:stream.write((json.dumps(record,separators=(',',':'))+'\n').encode())
                else:out.append(record)
        if ct%5==0:gc.collect()
        if ct%10==0:print(ct,i,dims,terms,time.perf_counter()-tm,flush=True)
    print(total,dims,terms,flush=True)
    x=dict(n=n,k=k,classes=ct,dmin=dmin,dmax=dmax,lo=lo,hi=hi,rows=out)
    if save and not batch:stream.close()
    if save and batch:
        b=json.dumps(x,separators=(',',':')).encode()
        (results/name.replace('jsonl.gz','json.gz')).write_bytes(gzip.compress(b,compresslevel=5,mtime=0))
    return x
if __name__=='__main__':
    import gc
    from v20rfseven_guard import install
    install(950)
    execute(*map(int,sys.argv[1:]))
