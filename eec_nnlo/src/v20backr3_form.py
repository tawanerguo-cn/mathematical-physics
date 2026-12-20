"""Three-parton collinear regions, before transverse integration."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(930)
from v20backr3_source import *
from math import factorial as fac,comb,prod
from itertools import combinations_with_replacement,combinations,product
from v20input import save_lines
import gzip
import json
small=(6,10,12,14)
hard=(3,5,9,7,11,13,15)

@lru_cache(None)
def geo():
    G=defaultdict(list)
    for i,rr in plan().items():
        for j,(_,_,_,T,sw,A,X,*_)in enumerate(rr):
            if T:
                assert all(x&1 for x in X)
                G[sw,A,X].append((i,j))
    return sorted(G.items())

def src(ix):
    (sw,A,X),rm=geo()[ix]
    t=defaultdict(P);count=0
    for i,j in rm:
        row,U=read(path(i))['rows'][j]
        E=row[7]
        h=tuple(-E.count(q)for q in (5,9,7,11,13,6,10,12,14))
        x,y,a,c,f,d,e,g,r=h
        for color,n,k,m0,mx,my,ma,mc,mf,*u in U:
            p=P(list(map(Q,u.pop())))
            key=(color,n,k,(x+mx,y+my,a,c,f),(d+ma,e+mc,g+mf,r),tuple(u[:len(A)]),tuple(u[len(A):]))
            t[key]+=p
        count+=len(U)
    return count,{key:v for key,v in t.items()if v}

def summary():
    C=Counter()
    for i,(k,rr)in enumerate(geo()):
        if not all(path(r).exists()for r,_ in rr):continue
        count,T=src(i);K=Counter(t[1]for t in T)
        C.update(K)
        print(i,k,len(rr),count,len(T),sorted(K.items()),flush=True)
    print('totals',C)

def inc(v,i,t):
    a=list(v);a[i]+=t
    return tuple(a)
def plus(u,v):return tuple(a+b for a,b in zip(u,v))
@lru_cache(None)
def external(w,r):
    out=[]
    for i,j,k in product(*(range((r if t else 0)+1)for t in w[2:])):
        if i+j+k>r:continue
        a=(i,j,k)
        s=prod(comb(q-p-1,q)for p,q in zip(w[2:],a)if q)*(-1)**sum(a)
        out.append((sum(a),tuple(w[:2])+tuple(p-q for p,q in zip(w[2:],a)),(*a,0),s))
    return tuple(out)
@lru_cache(None)
def Hcoeff(H,r):
    return prod((P([H-j,-2])for j in range(r)),start=P([1]))/fac(r)
@lru_cache(None)
def looprefs(A,X,r):
    # H, mixed F, and quadratic inactive-inactive F.
    H=[(1,i,None,None)for i in range(len(X))]
    F=[(1,i,j,small.index((x^a)&14))for i,x in enumerate(X)for j,a in enumerate(A)if (x^a)&14 in small]
    W=[(2,i,j,small.index(x^y))for i,x in enumerate(X)for j,y in enumerate(X)if i<j and x^y in small]
    B=H+F+W;out=[]
    for m in range(r+1):
        for parts in combinations_with_replacement(range(len(B)),m):
            h=z=t=0;ang=[0]*4;mu=[0]*len(A);v=[0]*len(X)
            for q in parts:
                order,i,j,g=B[q]
                t+=order
                v[i]+=1
                if j is None:h+=1
                else:
                    ang[g]+=1
                    if order==2:v[j]+=1;z+=1
                    else:mu[j]+=1
            if t>r:continue
            c=Q(fac(h)*(-1)**(m-h),prod(fac(u)for u in Counter(parts).values()))
            out.append((t,h,h+z,tuple(ang),tuple(mu),tuple(v),c))
    return tuple(out)

def amp(ix):
    (sw,A,X),rm=geo()[ix]
    count,T=src(ix)
    D=defaultdict(P)
    for (c,n,k,w,q,mu,v),p in T.items():
        H=2*k+len(X)+sum(v)-len(A)-sum(mu)
        for t,h,j,u,a,b0,C in looprefs(A,X,-n):
            V=plus(v,b0);M=plus(mu,a)
            r=p*Hcoeff(H,h)*(C*prod(fac(x)for x in V))
            for s,W,Y,z in external(w,-n-t):
                key=c,n+t+s,k-j,W,plus(plus(q,u),Y),M,V
                D[key]+=r*z
    return count,len(T),{k:v for k,v in D.items()if v}

def dest(ix):return results/'v20backr3_amp'/f'{ix:03}.jsonl.gz'
def pack(start=0,stop=1000):
    ti=time.perf_counter()
    for ix,((sw,A,X),rr)in enumerate(geo()):
        if not start<=ix<stop or not all(path(i).exists()for i,j in rr):continue
        fn=dest(ix)
        if fn.exists():continue
        count,srcsize,T=amp(ix)
        fn.parent.mkdir(exist_ok=True)
        tmp=fn.with_suffix('.part')
        save_lines(tmp,([*k,list(map(str,w.coeffs()))]for k,w in T.items()))
        tmp.replace(fn)
        print(ix,(sw,A,X),count,srcsize,len(T),sorted(Counter(t[1]for t in T).items()),round(time.perf_counter()-ti,1),round(usage()[1]),flush=True)
def unpack(ix):
    with gzip.open(dest(ix),'rt',encoding='utf8')as f:
        for s in f:
            c,n,k,w,q,mu,v,p=json.loads(s)
            yield (c,n,k,tuple(w),tuple(q),tuple(mu),tuple(v)),P(list(map(Q,p)))

if __name__=='__main__':
    if len(sys.argv)>1:pack(*map(int,sys.argv[2:]))
    else:summary()
