"""Exactly resolve all physical RR directions at fixed interior z by one list of shape-independent supports."""
from itertools import permutations,product,combinations
from functools import lru_cache
from collections import Counter,defaultdict
from math import prod
from v4toric import refine,dot
from v7energy import root
import json,time,sys,subprocess,math
dimension=8
zero=(0,)*dimension
ident=tuple(tuple(int(i==j) for i in range(dimension)) for j in range(dimension))
def plus(x,y):return tuple(a+b for a,b in zip(x,y))
def minus(x,y):return tuple(a-b for a,b in zip(x,y))
@lru_cache(None)
def minimal(X):
    if len(X)<=1:return X
    if zero in X:return (zero,)
    return tuple(x for x in X if not any(all(a<=b for a,b in zip(y,x)) for y in X if y!=x))
def trim(S):return minimal(tuple(sorted(set(S))))
def add(*args):return trim([v for x in args for v in x])
@lru_cache(None)
def times(x,y):
    if x==(zero,):return y
    if y==(zero,):return x
    return trim([plus(i,j) for i in x for j in y])
def mul(*args):
    x=(zero,)
    for y in args:x=times(x,y)
    return x
def sq(x):return trim([plus(a,a) for a in x])
def part(signs):
    return [((zero,),(x,)) if i else ((x,),(zero,)) for i,x in zip(signs,ident)]
def chart(order,parity,swapped,signs):
    (a,L),(v,V),(w,W),(x,X),(y,Y),(p,P),(q,Q),(u,U)=part(signs)
    I=(zero,)
    S=sq(a)
    # Coordinates alpha/chi, v, w, two phi gaps, two theta gaps, transverse cosine
    j=order.index(0)
    if j==0:gaps=[a,x,mul(X,y),mul(X,Y)];jac=X
    if j==1:gaps=[mul(a,x),mul(a,X),y,Y];jac=a
    if j==2:gaps=[mul(a,x),mul(a,X,y),mul(a,X,Y),I];jac=mul(a,a,X)
    def phi(i,k):
        s=order.index(i)+1
        t=order.index(k)+1 if k>=0 else 0
        s,t=sorted((s,t))
        rev=(parity[i-1] if i>0 else 0)^(parity[k-1] if k>0 else 0)
        z=sq(add(*gaps[s:t]));r=sq(add(*(gaps[:s]+gaps[t:])))
        return (r,z) if rev else (z,r)
    th=[p,add(p,mul(P,q))]
    cth=[P,mul(P,Q)]
    if swapped: th.reverse();cth.reverse()
    dot12,anti12=phi(1,2)
    common=sq(mul(P,q))
    UU=add(common,mul(*cth,dot12),mul(*th,u))
    AA=add(common,mul(*cth,anti12),mul(*th,U))
    D=add(W,mul(w,AA))
    dirs=[[add(sq(th[k]),mul(cth[k],phi(k+1,i)[0])) for k in range(2)] for i in (-1,0)]
    energies=[mul(w,D),W]
    cls=[mul(v,L),mul(V,L)]
    # numerator supports after multiplication by D, up to positive analytic units
    edge={(2,3):mul(S,w,W,UU),(2,4):mul(S,w,AA),(3,4):mul(S,W,D)}
    edge[0,1]=mul(v,V,L,L,D)
    for i,k in product(range(2),repeat=2): edge[i,k+2]=mul(cls[i],energies[k],dirs[i][k])
    basis=[D,*th,*cth]
    ext={}
    for n in range(32):
        if not 2<=n.bit_count()<=4:continue
        Z=[i for i in range(5) if n>>i&1]
        side=[i for i in Z if i>=2]
        tag=[i for i in Z if i<2]
        rest=[edge[i,j] for i,j in combinations(Z,2) if (i<2)==(j<2)]
        if not tag or not side:
            H=add(*rest) if len(side)<3 else mul(S,D)
            ext[n]=H;basis.append(H);continue
        if len(side)==3:rest=[mul(S,D)]
        bar=add(*rest,*(mul(cls[i],D) for i in tag))
        ext[n]=bar if 4 in Z else add(*rest,*(edge[i,k] for i in tag for k in side))
        basis.extend([bar,ext[n]])
    # Geometric measure (d log); dimension factors divided separately
    measure=[(a,3,4),(L,5,4),(jac,1,0),(P,1,0),(mul(v,V),2,2),(mul(w,W),1,2),
             (D,-2,-2),(mul(u,U),-1,1),*((z,0,2) for z in th),*((z,1,0) for z in cth)]
    supports=sorted(set(s for s in basis if len(s)>1),key=lambda x:(len(x),x))
    return tuple(supports),measure,ext,D
def charts():
    return product(permutations((0,1,2)),product((0,1),repeat=2),range(2),product((0,1),repeat=8))
@lru_cache(None)
def normalize(t):
    lo=tuple(map(min,zip(*t)))
    z=[minus(e,lo) for e in t]
    g=math.gcd(*(v for e in z for v in e))
    return tuple(tuple(a//g for a in x) for x in z)
def group(tag):
    supports,measure,ext,D=chart(*tag)
    return tuple(sorted({normalize(s) for s in supports},key=lambda x:(len(x),x)))
def run():
    start=time.monotonic()
    wd=root/'build/ell9';wd.mkdir(exist_ok=True,parents=True)
    tags=list(charts())
    groups=[group(tag) for tag in tags]
    cnt=Counter(groups)
    print('primary',len(tags),'normalized supports',len(cnt),flush=True)
    subprocess.run(['g++','-O3','-std=c++17',str(root/'src/v4fan.cpp'),'-o',str(wd/'fan')],check=True)
    with open(wd/'problem','w') as out:
        for j,g in enumerate(cnt):
            print(j,cnt[g],8,0,len(g),file=out)
            for a in g:print(len(a),*(s for t in a for s in t),file=out)
    with open(wd/'problem') as inp,open(wd/'counts','w') as out:
        subprocess.run([str(wd/'fan'),'1','0',str(wd/'rays'),str(wd/'cones')],stdin=inp,stdout=out,check=True)
    total=peak=coord=det=templates=0;rr=defaultdict(list)
    with open(wd/'counts') as inp:
        for g,row in zip(cnt,inp,strict=True):
            j,m,d,leaves,n,detmax,l1,hashcode=map(int,row.split()[:8])
            coord=max(l1,coord);det=max(det,detmax)
            total+=cnt[g]*leaves;peak=max(peak,leaves);templates+=leaves
    print(total,peak,coord,det,templates,round(time.monotonic()-start,1),flush=True)
    with open(wd/'rays') as inp:
        for row in inp:
            j,*r=map(int,row.split())
            rr[j].append(tuple(r))
    return tags,groups,rr,dict(primary=len(tags),systems=len(cnt),cells=total,peak=peak,max_ray_norm=coord,max_det=det,templates=templates)
def certify(tags,groups,rays,obj):
    import numpy as np
    from fractions import Fraction
    import hashlib
    wd=root/'build/ell9';stats=Counter()
    codes={g:i for i,g in enumerate(dict.fromkeys(groups))}
    with open(wd/'cones') as fi:
        for key,line in zip(codes,(wd/'counts').read_text().splitlines(),strict=True):
            k,m,d,count,n=map(int,line.split()[:5])
            rows=np.array([next(fi).split() for _ in range(count)],dtype=np.int64)
            R=rows[:,2:].reshape(count,d,d)
            assert min(rows[:,0])==max(rows[:,0])==k==codes[key]
            assert R.min()>=0 and R.max()<=21
            assert max(abs(abs(np.linalg.det(R))-rows[:,1]))<1e-9
            den=R.sum(axis=2).prod(axis=1)
            tab=Counter(zip(map(int,rows[:,1]),map(int,den)))
            assert sum(Fraction(i*j,k) for (i,k),j in tab.items())==1
            V,I=np.unique(R.reshape(-1,d),axis=0,return_inverse=True)
            assert set(rays[k])==set(map(tuple,V)) and len(V)==n
            I=I.reshape(count,d)
            for support in key:
                val=V@np.array(support,dtype=np.int64).T
                assert np.all(np.any(np.all((val==val.min(axis=1,keepdims=True))[I],axis=1),axis=1))
        assert not fi.read().strip()
    for tag,key in zip(tags,groups):
        s,M,E,D=chart(*tag)
        R=np.array(rays[codes[key]],dtype=np.int64)
        @lru_cache(None)
        def ord(p):return (R@np.array(p,dtype=np.int64).T).min(axis=1)
        a=R.sum(axis=1)+sum(x*ord(p) for p,x,y in M)
        b=sum(y*ord(p) for p,x,y in M)
        bound=np.max([ord(p)-ord(D) for p in E.values()],axis=0)
        assert a.min()>=0 and b.min()>=0 and (bound<=b).all() and np.all(a[b==0]>0)
        stats.update(map(int,b))
    obj.update(slope_count=dict(sorted(stats.items())),volume_all_one=True,common_minima=True,counts_sha256=hashlib.sha256((wd/'counts').read_bytes()).hexdigest())
    print('certified',obj,flush=True)
    return obj
if __name__=='__main__':
    obj=certify(*run())
    (root/'results/v9ellfan.json').write_text(json.dumps(obj,indent=1)+'\n')
