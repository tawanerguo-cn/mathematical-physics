"""Integer Taylor coefficients at joint X,Y,t regions, with one optional free axis."""
from v20backneg_plan import *
if __name__=='__main__':install(865)
from math import factorial
z=(0,0,0);y=(0,0);b=P([0,1]);one=P([1])
def ok(d,r):return d[0]<=r[0]and d[1]<=r[1]and d[2]<=r[2]
def du(d,a):return (d[0]+a[0],d[1]+a[1],d[2]+a[2])
def dy(d,a):return (d[0]+a[0],d[1]+a[1])
def diff(d,a):return (d[0]-a[0],d[1]-a[1],d[2]-a[2])
def jet(w):return w.truncate(7)
def pp():return P([])
@cache
def factor(u,m):
    # x,y,t are slots 0,1,2; slots 3,4,5 are their complements. 
    if m<6:
        h=m%3
        if u==h:return (z,eps(2,int(m>=3))),()
        if m<3:return (eps(3,h),y),()
        return (z,y),((eps(3,h),y,-1),)
    # C=1-X t-Y(1-t), D=1-X(1-t)-Y t.
    if u==2:
        return (z,y),(((1,0,0),eps(2,m-6),-1),((0,1,0),eps(2,7-m),-1))
    if u==1:
        if m==6:return (z,(0,1)),(((0,0,1),(1,-1),1),((1,0,1),(0,-1),-1))
        return (z,y),(((1,0,0),y,-1),((1,0,1),y,1),((0,0,1),(1,0),-1))
    if m==6:return (z,y),(((1,0,1),y,-1),((0,1,0),y,-1),((0,1,1),y,1))
    return (z,y),(((1,0,0),y,-1),((1,0,1),y,1),((0,1,1),y,-1))
def slots(m):return (0,1,3,4,2,5,6,7)[m]
@cache
def mass(u,m):
    d=z;v=y;T={(z,y):1}
    for i in INDEX[m]:
        (a,h),sub=factor(u,slots(i))
        d=du(d,a);v=dy(v,h)
        U=Counter()
        for (e,w),k in T.items():
            U[e,w]+=k
            for f,g,q in sub:U[du(e,f),dy(w,g)]+=q*k
        T=U
    return d,v,tuple((e,w,k)for (e,w),k in T.items()if k)
@cache
def powers(u,m,k,r):
    # Smooth factors only.
    (_,a),sub=factor(u,m)
    h=tuple(t*k for t in a)
    S={(z,h):one}
    if not sub:return S
    q=P([k,-2 if m in (3,4)else -1 if m==5 else 0])
    last={(z,h):1}
    C=one
    for j in range(1,sum(r)+1):
        C=jet(C*(q-(j-1))/j)
        if not C or not last:break
        L=Counter()
        for (d,w),n in last.items():
            for e,v,i in sub:
                f=du(d,e)
                if ok(f,r):L[f,dy(w,v)]+=n*i
        last=L
        for key,n in L.items():
            if n:S[key]=S.get(key,pp())+C*n
    return S
@lru_cache(60000)
def outer(u,ext,row,r):
    R=Counter(dict(zip(MASK,row)))
    R.subtract(ext)
    h=plus(POWERS,masks(R))
    T={(z,((h[1]if u==1 else h[4]),0)if u!=3 else y):one}
    for i in (2,3,5,6,7):
        A=powers(u,slots(i),h[i],r)
        U=defaultdict(pp)
        for (d,w),p in T.items():
            for (e,v),q in A.items():
                f=du(d,e)
                if ok(f,r):U[f,dy(w,v)]+=jet(p*q)
        T=U
    return [(diff(r,d),w,p)for (d,w),p in T.items()if p]
@cache
def base(u,H,U):
    n=len(H);lead=[];sub=Counter()
    target=tuple(int(h!=u)for h in range(3))
    for i,j,m,t in chord(H):
        d,w,E=mass(u,m)
        s=diff(du(du(U[i],U[j]),d),target)
        assert min(s)>=0
        v=plus(eps(n,i),eps(n,j))
        for e,h,a in E:
            f=du(s,e)
            if any(f):sub[f,dy(w,h),v]+=a
            else:
                assert a==1
                lead.append((i,j,*dy(w,h)))
    return tuple(lead),tuple((d,w,v,q)for (d,w,v),q in sub.items()if q)
@lru_cache(25000)
def inner(u,H,U,L,nusum,r):
    F,T=base(u,H,U)
    t=[j for j in T if ok(j[0],r)]
    n=len(H);unit=(0,)*n
    out=defaultdict(pp);last={(z,y,unit):1}
    p=Counter({(z,unit):1})
    q=P([2*L-n-nusum,-2]);C=one
    for h in range(sum(r)+1):
        layers=Counter()
        for (d,e),k in p.items():
            for j,f in enumerate(U):
                if not any(f):continue
                g=du(d,f)
                if ok(g,r):layers[g,plus(e,eps(n,j))]+=k
        for (d,e),k in p.items():
            if k:out[d,e]+=k*C
        C=jet(C*(q-h)/(h+1))
        p=layers
    ans=defaultdict(pp)
    for h in range(sum(r)+1):
        if not last:break
        layers=Counter()
        for (d,w,v),k in last.items():
            for (d0,e),m in out.items():
                if du(d0,d)==r:ans[w,plus(v,e),L+h]+=m*Q(k*(-1)**h,factorial(h))
            for f,a,g,s in t:
                m=du(d,f)
                if ok(m,r):layers[m,dy(w,a),plus(v,g)]+=k*s
        last=layers
    return [(w,v,i,p)for (w,v,i),p in ans.items()if p]
def target(u,deep=False):return results/f'v20backneg_{"deep"if deep else "axis"}{u}.jsonl.gz'
def run(lo=0,hi=1016,deep=False):
    from itertools import chain as chain0
    start=time.monotonic();groups=defaultdict(pp);seen=Counter();last=-150
    for i,c,plan,Y in chain0(records(lo,hi),records(lo,hi,True)if deep else ()):
        u,o,ext,H,U,S,F,rem=plan
        if i>last+100:
            print(i,seen,len(groups),round(time.monotonic()-start),usage(),flush=True);last=i
        A=base(u,H,U)[0]
        assert A==labels(u,F)
        tag=(len(H),S,A)
        # First sum all powers of b for identical input rows.
        buckets=defaultdict(pp)
        for r,lap,m,v,j,q in Y:
            buckets[tuple(r),lap,tuple(m),tuple(v)]+=P([0]*j+[Q(q)])
        for (r,lap,m,v),p in buckets.items():
            if not p:continue
            seen[u]+=1
            for e,w,g in outer(u,ext,m,r):
                for h,t,l,q in inner(u,H,U,len(H)-2-lap,sum(v),e):
                    key=(u,tag,c,plus(t,v),l,dy(w,h))
                    groups[key]+=jet(p*g*q)
    print('final',seen,len(groups),round(time.monotonic()-start),usage(),flush=True)
    for u in (1,2,3):
        def save():
            for (a,tag,c,nu,l,h),p in groups.items():
                if not deep:p=p.truncate(5)
                if a==u and p:yield [tag,c,nu,l,h,list(map(str,p.coeffs()))]
        save_lines(target(u,deep),save())
    print(Counter((u,c)for (u,tag,c,nu,l,h),p in groups.items()if p),flush=True)
def data(u,deep=False):
    with gzip.open(target(u,deep),'rt',encoding='utf8')as fp:
        for line in fp:
            (n,S,F),c,v,l,h,p=json.loads(line)
            yield (n,tuple(S),tuple(map(tuple,F))),c,tuple(v),l,tuple(h),P([Q(q)for q in p])
if __name__=='__main__':
    if sys.argv[1:]==['deep']:run(deep=True)
    else:run(*map(int,sys.argv[1:]))

