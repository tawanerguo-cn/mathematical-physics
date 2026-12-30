"""Last p=013 fraction J=5, split the two crossing pairs of positive rays."""
from v20jetF13_triangle import *
from v20raycompress import common
from pathlib import Path

def prepare(i,j,tri,T):
    x,y,r,s,u,v,t,a,d=ring().gens()[:9]
    R=r if i else r+u
    U=r+u if i else u
    L=a+d if j else a
    M=d if j else a+d
    A=1+L;B=1+M;X=1+x
    K=(1+s)*X+R*x
    factors=[[(x,1)],[(R,1),(x,1),(X,-1)],[(s,1)],[(U,1),(B,1),(M,-1)],
             [(L,1)],[(M,1)],[(X,1)],[(A,1)],[(B,1)],[(K,1),(X,-1)],
             [(1+s*A*B,1)],[(K+U,1),(B,1)],[(M+U*B,1),(M,-1)],
             [(x,1),(R*A+L,1)]]
    ranges=[0,4,2,8,3,7] if i else [0,2,4,8,3,7]
    if j:ranges[-1],ranges[-3]=ranges[-3],ranges[-1]
    H={fkey(ring().gens()[k]):zero(1)for k in ranges}
    lookup={fkey(f):F for f,F in zip(tri.F,factors)}
    for g,m in tri.D.items():
        for f,h in lookup[g]:add(H,f,m,h)
    S=Set(H)
    seq=[S.product(lookup[z])for z in tri.K.keys]
    assert all(c==1 for c,g in seq)
    pre=S.product([(x,1),(B,1),(X,-1),(M,-1)])[1]
    V=defaultdict(Rat)
    for key,c in T.items():
        v=list(pre)
        for n,(_,a) in zip(key,seq):
            if n:
                for k,l in enumerate(a):
                    if l:v[k]+=l*n
        V[tuple(v)]+=c
    return H,{k:v for k,v in V.items()if v},ranges

def probe(i,j):
    R=Triangle((13,15),(5,))
    H,A,order=prepare(i,j,R,R.expression())
    A=vectors(A,8);Z=mzv(6);C=Z.base
    print(i,j,order,len(A),flush=True)
    for k,x in enumerate(order):
        L=Stage(H,tuple(order[k:]))
        print('stage',x,L.n,L.s,L.r0,L.r1,L.flags,flush=True)
        if k==5:break
        H,C=L.advance(C,Z,k in (0,3))
        print('dim',C.nrows(),flush=True)
        if C.nrows()>170:break

def shift_x(H,T):
    K=Set(H)
    x=ring().gens()[0]
    i=K.lookup[fkey(x)]
    j=K.lookup[fkey(1+x)]
    V=defaultdict(Rat)
    for t,v in T.items():
        m=t[i];assert m>=0
        for l in range(m+1):
            k=list(t);k[i]=0;k[j]+=l
            V[tuple(k)]+=v*(comb(m,l)*(-1)**(m-l))
    return {k:v for k,v in V.items()if v}

def step(i,j,kmax=2):
    R=Triangle((13,15),(5,))
    H,T,order=prepare(i,j,R,R.expression())
    A=vectors(shift_x(H,T),8);Z=mzv(6);C=Z.base
    print(i,j,order,len(A),flush=True)
    for k,x in enumerate(order):
        if k==kmax:break
        A=common(A,H)
        L=Stage(H,tuple(order[k:]))
        ix=Set(H).lookup.get(L.x0)
        drop=ix is None or all(t[ix]>=0 for t in A)
        print('stage',x,L.n,L.s,L.r0,L.r1,len(A),drop,flush=True)
        if k==5:break
        H,C=L.advance(C,Z,drop)
        print('dim',C.nrows(),flush=True)
        if len(A)*C.nrows()>130000:break
        A=forward(A,L,True)
        print('out',len(A),flush=True)
        for idx,f in enumerate(Set(H).keys):
            print(idx,pp(f),min(t[idx]for t in A),max(t[idx]for t in A),flush=True)

if __name__=='__main__':step(0,0,3)
