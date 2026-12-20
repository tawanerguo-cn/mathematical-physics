"""Positive parallel scalar with (x-y)/(x+y+r+s) inserted in the K3q;4 master.
After the g primitive the change affects integer exponents only.
"""
from v20jetdbl_poly import (raw,Stage,Set,Mat,forward,mzv,reduce,ring,Y,Q,pol,compress,
                            fkey,eye,zero,prod,plusmat)
from v20rfdbl import filename
from time import monotonic
import json,gzip

ORDER=(4,5,3,0,1,2)
K=5   # b^-5 on entering the terminal axis
def initial(n=1):
    # The polynomial at N=1 is (2+3b)(p-1); keep this b-prefactor
    # in the final colour coefficient as in v20rfdbl_sum.
    from v20jetdbl_walk import initial as unweighted
    from flint import fmpq_poly as Poly
    from math import factorial
    D,_=unweighted(K);P=Set(D)
    def choose(j):
        return prod((Poly([n+1-i,3])for i in range(j)),start=Poly([1]))/factorial(j)
    V={}
    for i in range(n+1):
        coeff,key=P.product([(a,p+d)for (a,p,z),d in zip(raw(),
                        (n,n,n,n,i,-n,0,n,0,0,0,-n,0,0,0),strict=True)])
        poly=Poly([2*i-1])if n==1 else choose(i)*choose(n-i)*((-1)**(n-i))
        V[key]=Mat([[poly[j]*coeff]for j in range(K+1)])
    return D,V

def ready(trace=True):
    t=monotonic()
    D,A=initial();Z=mzv(7);C=Z.base
    for i,j in enumerate(ORDER[:3]):
        L=Stage(D,ORDER[i:])
        k=Set(D).lookup.get(L.x0)
        drop=k is None or all(u[k]>=0 for u in A)
        D,C=L.advance(C,Z,drop)
        A=forward(A,L)
        if trace:print('stage',j,len(A),C.nrows(),drop,round(monotonic()-t,2),flush=True)
    L=Stage(D,ORDER[3:])
    D,C=L.advance(C,Z,True)
    assert C.nrows()==90
    return L,C,A

def save(level,h,W):
    def row(v):return [(list(map(int,m)),int(c.p),int(c.q))for m,c in v.terms()]
    p=filename(1,'parallel_p'+str(level),'json.gz')
    with gzip.open(p,'wt',encoding='utf8')as f:
        json.dump([h,[(i,j,row(v))for (i,j),v in W.items()if i<=K]],f)

def load(level):
    p=filename(1,'parallel_p'+str(level),'json.gz')
    with gzip.open(p,'rt',encoding='utf8')as f:h,U=json.load(f)
    return tuple(h),{(i,j):Y.from_dict({tuple(m):Q(a,d)for m,a,d in terms})for i,j,terms in U}

def yray(L,h,W):
    P=Set(L.D)
    h,W=compress([(h,{k:p for k,p in W.items()if k[0]<=K})],[pol(f,2)for f in P.keys])
    print('compressed',h,sum(map(len,W.values())),flush=True)
    y,q=(P.lookup[fkey(x)]for x in ring().gens()[1:3])
    A={}
    for (i,j),S in W.items():
        for (r,t),v in S.terms():
            p=list(h);p[y]+=int(r);p[q]+=int(t);a=tuple(p)
            if a not in A:A[a]=Mat(K+1,L.n)
            A[a][i,j]+=v
    L.E=eye(L.dim);L.out=zero(L.dim,1)
    D=L.connection();L.outconn=D
    print('Y',len(A),L.dim,flush=True)
    from v20rfsplit import strong
    B=strong(A,L,K+1,1,True)
    print('Y after',len(B),flush=True)
    h=list(map(min,zip(*B)))
    g=[pol(k,2)for k in sorted(D)]
    W={}
    for key,U in B.items():
        P=prod((q**(j-i)for i,j,q in zip(h,key,g)if i!=j),start=Y.constant(1))
        for i,row in enumerate(U.tolist()):
            for j,v in enumerate(row):
                if v:W[i,j]=W.get((i,j),0)+P*v
    h,W=compress([(h,W)],g)
    print('terminal',h,len(W),max(v.degrees()for v in W.values()),min(i for i,j in W),flush=True)
    return h,W

def run(stage):
    timer=monotonic()
    L,C,A=ready()
    if 'probe'in stage:return
    if 'x'in stage:
        h,W=reduce(L,A)
        save(2,h,W)
        print('X elapsed',round(monotonic()-timer,2),flush=True)
    if 'y'in stage:
        h,W=yray(Stage(L.outconn,(1,2)),*load(2))
        save(1,h,W)
        print('Y elapsed',round(monotonic()-timer,2),flush=True)
if __name__=='__main__':
    import sys
    from v20rfguard import guard
    guard(1000)
    run(sys.argv[1:]or ['x','y'])

