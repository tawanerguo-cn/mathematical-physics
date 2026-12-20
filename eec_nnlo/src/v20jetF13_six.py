"""Two orderings of transfer fractions in the reflected 012 graph."""
from v20jetF13_direct import *
from v20jetF13_cache import write,read
from v20rayaudit import audit
from v20jetF13_pack import compress

def expand_support(A,L):
    keys=Set(L.D)
    T=[i for i in L.outconn if i not in L.D]
    if not T:return A
    L.D=dict(L.D)
    for f in T:L.D[f]=zero(L.n)
    order=[keys.lookup.get(f)for f in Set(L.D).keys]
    return {tuple(k[i]if i is not None else 0 for i in order):v for k,v in A.items()}

def setup(mode,col=0):
    tri=Triangle((13,15),(6,))
    T=tri.expression(col)
    x,y,r,s,u,v,t,a,d=ring().gens()[:9]
    A=1+a;D=1+d;X=1+x
    t1,t2=(D,d)if mode==0 else(d,D)
    N=A*D;M1=N-t1;M2=N-t2
    K=1+s+r
    W=K*X*N+u*t2
    J6=(1+s)*X*N+u*t2-x*t1
    P=s*N*N+M1*M2
    F=[[(x,1)],[(r,1)],[(s,1)],[(u,1)],[(t1,1),(M1,-1)],[(t2,1),(M2,-1)],
       [(X,1)],[(N,1),(M1,-1)],[(N,1),(M2,-1)],[(K,1)],[(P,1),(M1,-1),(M2,-1)],
       [(W,1),(M2,-1)],[(1+u,1)],[(J6,1),(N,1),(M1,-1),(M2,-1)]]
    order=(2,4,0,3,7,8)
    H={fkey(ring().gens()[k]):zero(1)for k in order}
    lookup={fkey(f):g for f,g in zip(tri.F,F)}
    for g,m in tri.D.items():
        for f,h in lookup[g]:add(H,f,m,h)
    S=Set(H)
    seq=[S.product(lookup[z])for z in tri.K.keys]
    assert all(c==1 for c,g in seq)
    pre=S.product([(A,1),(D,2),(M1,-2),(M2,-2)])[1]
    V=defaultdict(Rat)
    for key,c in T.items():
        v=list(pre)
        for n,(_,z) in zip(key,seq):
            if n:
                for k,l in enumerate(z):
                    if l:v[k]+=l*n
        V[tuple(v)]+=c
    return H,{k:v for k,v in V.items()if v},order

def calc(mode,col=0,stop=3,start=0):
    H,V,order=setup(mode,col)
    audit(H,V,order)
    A=vectors(V,8)
    C=(Z:=mzv(6)).base
    since=time.monotonic()
    ck=f'v20jetF13s_{mode}_{col}_'
    for k,x in enumerate(order[:-1]):
        if k==stop:break
        if k==start and k:A=read(ck+str(k))
        if x==0 and k>=start:A=project(A,H)
        L=Stage(H,order[k:])
        ix=Set(H).lookup.get(L.x0)
        drop=(ix is None or all(t[ix]>=0 for t in A))if k>=start else False
        print('stage',k,x,len(A),L.n,L.s,drop,round(time.monotonic()-since,2),flush=True)
        if k==4:
            H=L.connection()
            C=L.boundary(C,Z)
            L.E=eye(L.dim);L.out=C;L.outconn=H
        else:H,C=L.advance(C,Z,drop)
        if k<start:continue
        if k>=2:
            A=expand_support(A,L)
            A=compress(A,L)
        if len(A)*C.nrows()>1000000:
            write(ck+str(k)+'p',A)
            raise ArithmeticError('degree')
        A=forward(A,L,True)
        if k>=1:write(ck+str(k+1),A)
        print('out',len(A),C.nrows(),round(time.monotonic()-since,2),flush=True)
    return H,A,C
if __name__=='__main__':
    import sys
    calc(*map(int,sys.argv[1:]))
