"""Ordered rapidity sectors, two saturated gaps and a collinear RV loop."""
if __name__=='__main__':
    import v20rfseven_guard as guard
    guard.install(880)
    assert guard.keep
from v20backrad_rvtop import *
from itertools import islice


@cache
def regions(H,u):
    n=len(H);C=chord(H)
    f=tuple(int(j!=u)for j in range(3))
    out=[]
    for V in itertools.product(*(vertices(H,k)if k!=u else [(0,)*n]for k in range(3))):
        T=tuple(zip(*V))
        P0=tuple(i for i,t in enumerate(T)if not any(t))
        F0=tuple((i,j,w)for i,j,w,d in C if all((T[i][k]+T[j][k]+2*d[k])==2 for k in range(3)if k!=u))
        if not P0 or not F0:continue
        A=[eps(n,j)for j in P0]+[plus(eps(n,i),eps(n,j))for i,j,w in F0]
        if rank([(*v,int(sum(v)>1))for v in A])<n+1:continue
        assert all(t in (0,2) for v in T for t in v)
        U=tuple(tuple(t//2 for t in v)for v in T)
        out.append((f,U,P0,F0))
    return tuple(out)


def plans(e,M):
    for ii,H in enumerate(permM(M)):
        a0,ext=shift(e,L[ii])
        E0=tuple(map(int,DD[0]*0+sum((np.array(deg(*ends(j)))for j in ext),0)))
        for u in (0,1,2):
            if u==1 and ii:continue
            for f,U,P0,F0 in regions(H,u):
                D=diff(plus(E0,scaled(f,len(H)-2)),plus(*U))
                if min(D[:u]+D[u+1:])<1:continue
                yield a0,ext,H,u,U,P0,F0,D


def labels(u,F):
    A=[]
    for i,j,w in F:
        y=source(u,w)[0]
        off=deg(*ends(w))[u]
        v=plus(y,scaled(diff(r,x(2))if u==2 else r,off))
        A.append((i,j,v))
    return tuple(A)


def name(y):
    return ''.join(f'{a}^{v}'for v,a in zip(y,'XYZaijkSAC')if v)or'1'


def summary():
    count=Counter()
    for i,(e,M,R)in enumerate(getlines('RV')):
        for a0,ext,H,u,U,P0,F0,D in plans(e,tuple(M)):
            label=tuple((i,j,name(v))for i,j,v in labels(u,F0))
            count[(u,len(H),P0,label)]+=1
    print(len(count),sum(count.values()))
    for item,n in sorted(count.items()):print(*item,n)


def path(start,stop):
    return results/f'v20backm2_free_{start}_{stop}.jsonl.gz'


def collect(start=0,stop=1016):
    import v20kernel as ker
    t0=time.monotonic()
    cnt=Counter();tab=Counter()
    def records():
        for i,(e,M,R) in enumerate(getlines('RV')):
            if not start<=i<stop:continue
            plan=list(plans(e,tuple(M)))
            if not plan:continue
            f=ker.family('RV',i)
            for col in sorted(set(a[-1]for a in f.rows)):
                T=(v for v in f.loop_terms(col)if v[1]<=1)
                while True:
                    X=list(islice(T,6000))
                    if not X:break
                    cnt['raw']+=len(X)
                    m0=np.array([row[2]for row in X],dtype=np.int16)
                    x0=np.array([row[3]for row in X],dtype=np.int16)
                    l0=np.array([row[4]for row in X],dtype=np.int16)
                    lap=(l0-x0.sum(1))//2
                    for j,(a,ext,H,u,U,S,B,D) in enumerate(plan):
                        R0=m0[:,a]
                        r=np.array(D)-1-R0@DD-x0@np.array(U)-lap[:,None]*np.array([int(k!=u)for k in range(3)])
                        idx=np.flatnonzero((r[:,[k for k in range(3)if k!=u]]>=0).all(axis=1))
                        if not len(idx):continue
                        cnt[u]+=len(idx)
                        Y=[]
                        for k in idx:
                            d=tuple(map(int,r[k]));tab[u,d]+=1
                            Y.append([d,int(lap[k]),list(map(int,R0[k])),X[k][3],X[k][1],str(X[k][5])])
                        yield [i,j,col,Y]
            if i%50==0:print(i,round(time.monotonic()-t0),dict(cnt),flush=True)
    save_lines(path(start,stop),records())
    print('full',cnt,len(tab),round(time.monotonic()-t0),flush=True)


if __name__=='__main__':
    import sys
    if len(sys.argv)>1:collect(*map(int,sys.argv[1:]))
    else:summary()
