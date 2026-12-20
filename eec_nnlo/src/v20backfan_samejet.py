"""Laurent coefficient in the normals, keeping the full initial form on the quotient torus."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(875)
from v20backfan_samegeom import *
from v20backjet import pivots,poly,readpoly,plus,minus,le
from math import prod,factorial
import gc

def prepare(J,V,d,E,mset):
    _,cols=pivots(V,d)
    R=ctx.get(tuple('t'+str(j)for j in range(len(cols))))
    s0=(0,)*len(V);one=R.constant(1);B=[];first=[];inc=[];active=defaultdict(list)
    mset=set(mset)
    for i,Z in enumerate(J):
        bv=(V@Z[zero][0].T).min(1)
        B.append(bv)
        for m,(Y,C)in Z.items():
            if any(m)and not any(le(m,n)for n in mset):continue
            grade=(V@Y.T).T-bv
            T=defaultdict(Counter)
            for x,y,c in zip(grade.tolist(),Y[:,cols].tolist(),C):
                T[tuple(x)][tuple(y)]+=c
            for x,w in T.items():
                a=R.from_dict(dict(w))
                if any(m):active[m].append((i,x,a))
                elif any(x):inc.append((i,x,a))
                else:first.append(a)
    B=np.array(B,dtype=np.int64).T
    assert len(B.T)==len(first)==len(J)
    sb,st=units(E)
    @lru_cache(None)
    def floor(m):
        if m==zero:return s0
        j=next(i for i,v in enumerate(m)if v)
        return tuple(map(min,zip(*(plus(floor(minus(m,h)),x)for h,Z in active.items()if h[j]and le(h,m)for i,x,w in Z))))
    @lru_cache(None)
    def steps(m,g):
        if m!=zero:
            if not le(floor(m),g):return ()
            j=next(i for i,v in enumerate(m)if v)
            T=[]
            for h,Z in active.items():
                if not h[j]or not le(h,m):continue
                rem=minus(m,h);limit=minus(g,floor(rem))
                T.extend((i,rem,minus(g,x),w*Q(h[j],m[j]))for i,x,w in Z if le(x,limit))
            return T
        if any(z<0 for z in g):return ()
        j=next(i for i,v in enumerate(g)if v)
        return [(i,zero,minus(g,x),w*Q(x[j],g[j]))for i,x,w in inc if x[j]and le(x,g)]
    @lru_cache(None)
    def get(m,g,p,border):
        if m==zero and g==s0:return {(p,0,0):one}
        Y={}
        for i,rem,z,w in steps(m,g):
            if not p[i]and not ((sb[i]or st[i]) and border):continue
            t=list(p);t[i]-=1
            for (u,a,b),f in get(rem,z,tuple(t),border-int(not p[i])).items():
                v=f*w
                if p[i]:
                    key=(u,a,b);Y[key]=Y.get(key,0)+p[i]*v
                if a<border:
                    if sb[i]:
                        key=(u,a+1,b);Y[key]=Y.get(key,0)+sb[i]*v
                    if st[i]:
                        key=(u,a+1,b+1);Y[key]=Y.get(key,0)+st[i]*v
        return {k:v for k,v in Y.items()if v}
    return R,cols,first,B,get

def project(J,V,d,E,rows):
    R,cols,first,B,get=prepare(J,V,d,E,[r[3]for r,b in rows])
    agg=defaultdict(dict)
    z=R.constant(0)
    for (k,c,e,m,n,w,q),border in rows:
        n0,p0=base(k,n,w)
        g=tuple(map(int,-V@n0-B@p0))
        fac=Q((-1)**sum(m)*prod(factorial(i)for i in m),prod(factorial(i-1)for i in n[3:]))
        h=R.from_dict({tuple(n0[i]for i in cols):1})if all(n0[i]>=0 for i in cols)else None
        shift=tuple(min(0,n0[i])for i in cols)
        if h is None:h=R.from_dict({tuple(max(0,n0[i])for i in cols):1})
        for (p,u,v),f in get(m,g,p0,border-e).items():
            t=h*f
            for r,x in enumerate(q):
                if r+e+u>border:break
                if x=='0':continue
                key=(p,shift);a=agg[k,c,r+e+u,e+v]
                a[key]=a.get(key,z)+t*(fac*Q(x))
    get.cache_clear()
    out=[]
    for key,C in sorted(agg.items()):
        C={p:t for p,t in C.items()if t}
        if not C:continue
        low=tuple(min(0,*q)for q in zip(*(p for p,s in C)))
        shift=tuple(min(*q,0)if len(q)>1 else min(0,q[0])for q in zip(*(s for p,s in C)))
        N=z
        for (p,s),r in C.items():
            if s!=shift:r=r*R.from_dict({minus(s,shift):1})
            for i,(u,v)in enumerate(zip(p,low)):
                if u>v:r=r*first[i]**(u-v)
            N+=r
        if not N:continue
        D=R.from_dict({tuple(-u for u in shift):1})
        for y,p in zip(first,low):
            if p<0:D*=y**(-p)
        c=D.gcd(N)
        out.append((*key,poly(N//c),poly(D//c)))
    return cols,first,out

def gen(lo=0,hi=None):
    inputs=load(lo,hi)
    for i,line in enumerate(gzip.open(results/'v20backfan_samegeom.jsonl.gz')):
        if i<lo:continue
        if hi!=None and i>=hi:break
        j,A,E,rows=next(inputs)
        g,V,S,T,faces,err=json.loads(line)
        assert i==j==g and not err
        yield i,A,E,rows,np.array(V),S,T,faces

def run(d0=4,d1=5,lo=0,hi=541):
    t=time.perf_counter();scores=Counter();stats=Counter();term=Counter()
    dest=results/f'v20backfan_samejet_{d0}_{d1}_{lo}_{hi}.jsonl.gz'
    with gzip.GzipFile(dest,'wb',compresslevel=3,mtime=0)as f:
        for i,A,E,rows,V,S,T,faces in gen(lo,hi):
            if not any(d0<=d<=d1 for d,r,ids in faces):continue
            J=jet(A,E)
            superfaces=[(dd,set(rr),set(js))for dd,rr,js in faces if dd>d0]
            for d,r,ids in faces:
                if not d0<=d<=d1:continue
                lim=dict.fromkeys(ids,0)
                for dd,rr,js in superfaces:
                    if dd>d and rr.issuperset(r):
                        for j in js.intersection(lim):lim[j]=max(lim[j],dd-d)
                q=[(rows[j],b)for j,b in lim.items()if rows[j][2]<=b]
                if not q:continue
                cols,P,B=project(J,V[r],d,E,q)
                if not B:continue
                stats[d,len(cols)]+=1
                for k,c,b,u,x,y in B:
                    scores[k,d,b]+=1;term[k,d,b]+=len(x)
                record=[i,r,d,cols,list(map(poly,P)),B]
                f.write((json.dumps(record,separators=(',',':'))+'\n').encode())
            if i%7==0:gc.collect()
            if i%30==0:print(i,scores,round(time.perf_counter()-t,2),flush=True)
    print(stats,scores,term,round(time.perf_counter()-t,2),flush=True)

if __name__=='__main__':run(*map(int,sys.argv[1:]))
