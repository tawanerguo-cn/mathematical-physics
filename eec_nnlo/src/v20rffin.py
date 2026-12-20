"""Homogeneous all-colour four-cluster integrals with pure full-mass denominators."""
if __name__=='__main__':
    from v20rffin_guard import limit
    limit()
from v20rffin_data import db,degree
from v20jfull_split import *
from v20rayaudit import audit
from v20raypush import jump,Reduction,acc,zero,power
from v20jetdbl_general import close as finish
from v20jfull_compact import compact
from v20jetsch import gamma
from v20jetsch import fall,partition
from v20rffin_forward import fast
import sys,traceback

ctx.cap=13
stride=24


@lru_cache(None)
def gam(a):
    if a>=1:return Rat(gamma(a).coeffs())
    return gam(a+1)/Rat([a-2,-2])


@lru_cache(None)
def moments(p,D,n):
    a=n-sum(D)
    if a>=1:return derivatives(p,D,n)
    ls=tuple(i for i,v in enumerate(D)for _ in range(v))
    d=a-3
    A=defaultdict(lambda:ring().constant(0))
    for blocks in partition(ls):
        for labels in product((0,1),repeat=len(blocks)):
            f=sum(labels);u=len(labels)-f
            P=prod((mats(p,b)[z]for b,z in zip(blocks,labels)),start=ring().constant(1))
            if P:A[u,f]+=P
    return [(d-u,-1-d-f,P,Poly((gam(a)*Rat((fall(Poly([d,-3]),u)*
               fall(Poly([-1-d,2]),f)*((-1)**len(ls))).coeffs())).coeffs()))for(u,f),P in A.items()]


def pack(U,cols):
    H=defaultdict(Poly)
    for c,j,x,d,z in U:
        if c not in cols:continue
        if j+ctx.cap>=stride:raise ValueError('increase colour stride for this angular power')
        k=j+stride*cols.index(c)
        H[x,d]+=Poly([0]*k+[z])
    return H


def forest(k,U,cols,mode=Star,sec=0):
    I,p,J=k
    R=mode(I,p,J,sec)
    sums=R.K.lookup[fkey(R.total)]
    H=defaultdict(Poly)
    for (x,d),v in pack(U,cols).items():
        a=len(I)-sum(d)
        z,l=R.bare(x,d,a-3)
        h=list(l);h[sums]+=degree(I,J,x)
        for e,y in R.angavg(d,a-3).items():
            v2=Poly((y*gam(a)).coeffs())*z
            H[plus(e,h)]+=v*v2
    T={m:u for m,u in H.items()if u}
    if mode is FractionChart:
        G={};A={}
        for j,name in enumerate(R.K.keys):
            if R.D[name][0,0] or any(h[j]for h in T):
                u,m=R.change(name)
                G[j]=[(u,1),(1+R.g[11],-m)]
                for a,n in G[j]:expand(A,a,identity(1),n*int(R.D[name][0,0]))
        for a,n in R.jac:expand(A,a,sparse(1))
        for j in R.vars:expand(A,R.g[j],sparse(1))
        F=Set(A);z=F.product(R.jac)
        V={j:F.product(q)for j,q in G.items()}
        A0=defaultdict(Poly)
        for h,w in T.items():
            t=z
            for j,m in enumerate(h):
                if m:t=mul(t,power(V[j],m))
            A0[t[1]]+=w*t[0]
        return clean({k:exact(v)for k,v in A.items()},{k:m for k,m in A0.items()if m})
    return clean(R.D,T)


def gaussian(k,U,cols,strip=True):
    I,p,J=k
    g=ring().gens();u,f=mats(p);S=sum(g[:4]);n=len(I)
    H=chart(p,J);K=Set(H)
    fixed=[(S,-4-n),*[(sum(g[i]for i in range(4)if w>>i&1),-1)for w in J]]
    axes={i:K.lookup[fkey(g[i])]for i in choosevars(p)}
    A=defaultdict(Poly);cache={}
    for (x,D),q in pack(U,cols).items():
        for a,b,P,r in moments(p,D,n):
            if (a,b)not in cache:cache[a,b]=K.product([*fixed,(u,a),(f,b)])
            z,l=cache[a,b];w=list(l);w[K.lookup[fkey(S)]]+=degree(I,J,x)
            for i,v in enumerate(x):w[axes[i]]+=v+1+(i<2)
            for i in p:
                t=-1-D[i];w[axes[i+7]]+=t
                z/=factorial(t)
            r*=q*z
            for e,c in P.terms():
                v=w.copy()
                for i in axes:v[axes[i]]+=int(e[i])
                A[tuple(v)]+=r*c
    out={v:m for v,m in A.items()if m}
    return clean(H,out) if strip else (H,out)


def multi(A,L,cap,w,show=False):
    R=Reduction(L,cap-1)
    sh=jump(w,cap*w)
    tasks=defaultdict(dict);out={}
    from v20jseven_forward import gauge
    if len(L.order)==2 and len(A)>20:
        from v20jseven_split import split as partial
        tasks=partial(A,L,R,show)
    else:
        for d,y in A.items():
            for i,n,(c,h)in R.split(d):acc(tasks[i,n],h,y if c==1 else y*c)
    if show:print('partial',sum(map(len,tasks.values())),flush=True)
    while any(n!=-1 for i,n in tasks):
        i,n=max(tasks,key=lambda t:abs(t[1]+1))
        m=n+1
        if i:
            assert n<-1
            c,k=power(R.delta[0,i],m)
            tails={(k,0):R.H0*(-c)}
        elif n<0:tails={k:-v for k,v in R.ends(False,-m,0).items()}
        else:tails=R.ends(True,m,0)
        tails=[(k,jump(v*w,cap*w),M)for (k,v),M in tails.items()if v<cap and M]
        ks={}
        for j in range(R.s):
            if j==i or not L.M[j]:continue
            d=[0]*R.s;d[i]=m;d[j]-=1
            for a,u,(c,k)in R.frac(tuple(d)):
                if (a,u)==(i,n):continue
                assert abs(u+1)<abs(m)
                acc(ks,(a,u,k),-c*L.M[j])
        W=(L.right if n>=0 else L.M[i])*Q(-1,m)
        for h,y in gauge(tasks.pop((i,n)),L).items():
            r=(sh*y)*Q(1,m)
            if not r:continue
            t=r
            for _ in range(cap-2):
                t=sh*t*W
                if not t:break
                r+=t
            for k,S,M in tails:
                y=S*r
                if y:acc(out,plus(h,k),y*M)
            for (a,u,k),M in ks.items():acc(tasks[a,u],plus(h,k),r*M)
    for (i,n),group in tasks.items():
        for h,y in gauge(group,L).items():acc(out,h,y*R.E[i])
    R.frac.cache_clear();R.ends.cache_clear();R.red.cache_clear()
    return gauge({k:v for k,v in out.items()if v},L)


def pushall(D,E,order,cols,show=False):
    d=len(order);N=d+1;cap=N+1;w=len(cols)
    Z=mzv(N);C=Z.base
    A={k:Mat([[t[i+stride*j]]for i in range(cap)for j in range(w)])for k,t in E.items()}
    signed=False
    for i,j in enumerate(order):
        if not A:return {str(c):{}for c in cols}
        if len(A)>120:A=compact(A,D,show)
        if not A:return {str(c):{}for c in cols}
        L=Stage(D,order[i:])
        k=Set(D).lookup.get(L.x0)
        drop=k is None or all(u[k]>=0 for u in A)
        if show:print('stage',j,L.n,len(A),L.s,drop,L.flags,flush=True)
        if i+1==d and any(c!=1 for u in L.flags for k,c in u):
            signed=True
            L.E=eye(L.dim);L.out=zero(L.dim,1)
            L.outconn={f:None for f in D if not deg(f)[j]}
        else:D,C=L.advance(C,Z,drop)
        A=fast(A,L,cap,w,show,repack=True)
    if not signed:
        for k in A:
            for u,f in zip(k,Set(D).keys):
                if u:assert len(f)==1,(u,pp(f))
    h=sum(A.values(),zero(cap*w,L.dim if signed else C.nrows()))
    ans={}
    for t,c in enumerate(cols):
        v=rows(h,range(t,cap*w,w))
        if not v:ans[str(c)]={};continue
        V=finish(L,C,Z,v,show=show)if signed else coefficients(v,C,Z,N)
        ans[str(c)]={str(j):str(q)for j,q in normalise(V,d).items()if q}
    return ans


def plans(k,U,cols):
    I,p,J=k
    if p==(0,2):
        D,E=gaussian(k,U,cols);mode='gaussian'
    elif len(p)<3:
        cls=FractionChart if 4 in p else Star
        D,E=forest(k,U,cols,cls)
        mode=cls.__name__
    else:raise NotImplementedError(k)
    if not E:return mode,[]
    return mode,parts(D,E,p)


def solve(k,U,counts,show=False,planner=plans):
    global stride
    stride=max(stride,ctx.cap+1+max((r[1]for r in U),default=0))
    all_cols=sorted(counts)
    A=defaultdict(lambda:[Q(0)]*len(all_cols))
    for c,b,x,d,q in U:A[b,x,d][all_cols.index(c)]+=q
    if not A:
        return dict(I=k[0],p=k[1],J=k[2],counts=dict(counts),method='orbit_zero',units=[],
                    b={str(c):{}for c in all_cols})
    R,r=Mat(list(A.values())).rref()
    piv=pivot(R,r)
    cols=[all_cols[i]for i in piv]
    rel={str(c):{str(t):str(R[j,i])for j,t in enumerate(cols)if R[j,i]}for i,c in enumerate(all_cols)}
    method,V=planner(k,U,cols)
    out=[]
    for D,E,order in V:
        if not E:continue
        data=audit(D,E,list(order),False)
        bad=[r for r in data if not r[1]and r[2]<=0]
        if bad:raise ArithmeticError(('unregulated',bad))
        if show:print('unit',k,order,len(E),flush=True)
        a=pushall(D,E,order,cols,show)
        for c in all_cols:
            if c in cols:continue
            a[str(c)]=total({i:str(sy.sympify(q)*sy.Rational(t))for i,q in a[n].items()}
                            for n,t in rel[str(c)].items())
        out.append(dict(order=order,size=len(E),rays=len(data),b=a))
    return dict(I=k[0],p=k[1],J=k[2],counts=dict(counts),method=method,units=out,
                relations=rel,b={str(c):total(r['b'][str(c)]for r in out)for c in all_cols})


def run(N=1,which=(),limit=None,show=False,planner=plans,tag='base'):
    path=results/f'v20rffin_{tag}_{N}.json'
    errors=results/f'v20rffin_{tag}_{N}_errors.json'
    data=json.loads(path.read_text(encoding='utf8'))if path.exists()else {}
    err=json.loads(errors.read_text(encoding='utf8'))if errors.exists()else {}
    A=db(N);start=time.monotonic();n=0
    def save(d,f):
        tmp=f.with_suffix('.new')
        tmp.write_text(json.dumps(d,indent=1)+'\n',encoding='utf8')
        tmp.replace(f)
    for k,(U,cnt)in sorted(A.items(),key=lambda t:(len(t[0][1]),t[0])):
        s=str(k)
        if s in data or (which and k[1]not in which):continue
        t=time.monotonic()
        if show:print('start',k,len(U),flush=True)
        try:
            data[s]=solve(k,U,cnt,show,planner)
            save(data,path)
            err.pop(s,None)
            print('done',k,sum(cnt.values()),round(time.monotonic()-t,2),round(time.monotonic()-start,2),flush=True)
        except Exception as e:
            err[s]=traceback.format_exc()
            print('FAIL',s,type(e).__name__,str(e)[:180],flush=True)
            if show:traceback.print_exc()
            save(err,errors)
        n+=1
        if n%5==0:gc.collect()
        if limit and n>=limit:break
    save(err,errors)


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('--N',type=int,default=1)
    parser.add_argument('--show',action='store_true')
    parser.add_argument('patterns',nargs='*')
    args=parser.parse_args()
    run(N=args.N,which=[tuple(map(int,s))for s in args.patterns]or[(),(0,),(4,),(0,1),(0,2),(0,3),(0,4)],
        show=args.show)
