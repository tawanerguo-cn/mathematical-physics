"""Reduction of #281 in the a,tau,u,d,v order."""
from v20rayform import ring,fkey,Stage,Mat,Set,zero,eye,pp,deg
from v20treecalc import mzv
from v20jthirteen_fast import fast
from v20jetF13_pack import compress
from v20jetF13_six import expand_support
from v20rayform import plus,Q
from flint import fmpq_series as F,ctx
from math import factorial,comb
from collections import defaultdict
from time import perf_counter
from functools import lru_cache
from v20rb9_281 import source281,data
from v20ray import join,pivot,rows,columns
from pathlib import Path
import gzip,json
root=Path(__file__).resolve().parents[1]
build=root/'build'/'v20pure281'

order=(2,4,5,3,1,0)
x,v,a,d,t,u=ring().gens()[:6]
S=1+u+v
J=1+S*t
K=(1+x)*(1+u+a)*(1+v+d)-x*(S+a+d-t*a*d)
D0={fkey(g):Mat([[k]]) for g,k in [(x,0),(v,0),(a,0),(d,0),(t,1),(u,0),(S,0),(J,-2),(K,-2),(1+x,2)]}
g0=K.derivative(2)
g1=K-a*g0


def start():
    D={k:w for k,w in D0.items()if not deg(k)[2]}
    D[fkey(g0)]=zero(1)
    D[fkey(g1)]=Mat([[-2]])
    return D


def scalar(p=0,H=3,i=1,j=1,A=0,B=0,w=-2,r=1,N=8):
    D=start()
    T=Set(D)
    q,h=T.product([(g0,-i),(g1,i-p-3),(d,j-1),(t,r),(J,-2-w-r),(S,r-H),(1+x,3+p)])
    return {h:Mat([[int(k==0)]for k in range(N+1)])}


def push(A,order=order[1:],show=True,N=8,bval=None):
    Z=mzv(min(N,8))
    C=Z.base
    D=start()
    t0=perf_counter()
    for i,j in enumerate(order[:-1]):
        L=Stage(D,order[i:])
        r=Set(D).lookup[L.x0]
        drop=all(m[r]>=0 for m in A)
        if show:print('stage',j,L.n,L.s,L.r0,L.r1,len(A),drop,round(perf_counter()-t0,2),flush=True)
        D,C=L.advance(C,Z,drop)
        if i>=1 and len(A)>4:
            A=compress(expand_support(A,L),L,False)
            if show:print('packed',len(A),flush=True)
        if bval is None:
            A=fast(A,L,show)
        else:
            from v20pure281_finite import fixed
            A=fixed(A,L,bval)
    print('final',len(A),C.nrows(),round(perf_counter()-t0,2))
    print([(str(pp(k)),M.rank())for k,M in D.items()])
    return D,C,A


def expanded(W,tag=(2,0),N=8,bval=None):
    ctx.cap=N+2
    Y=Set(start())
    @lru_cache(None)
    def weight(k):
        # (eta)_{p-i} from the elementary a integral.
        f=F([1])
        for i in range(max(k,0)):f*=F([3+i,2] if bval is None else [3+i+2*bval])
        for i in range(-k):f/=F([2-i,2] if bval is None else [2-i+2*bval])
        return f
    @lru_cache(None)
    def powh(k):
        return F([1,1] if bval is None else [1+bval])**k
    T=defaultdict(F)
    for (p,H,i,j,A,B,w,r),poly in W.items():
        initial=Y.product([(g0,-i),(g1,i-p-3),(d,j-1),(t,r),(J,-2-w-r),
                           (S,r-H),(1+x,3+p)])[1]
        L=defaultdict(F)
        for (m,o,c,al,s),q in poly.terms():
            if c==2 and (al,s)==tag:L[int(o)]+=powh(int(m))*q
        for o,f in L.items():
            if not f:continue
            z=weight(p-i)*f/factorial(j-1)
            for r0 in range(A+1):
                for r1 in range(B+1):
                    k=list(initial)
                    for q,l in [(u,r0),(v,r1),(x,o),(1+x,-o)]:k[Y.lookup[fkey(q)]]+=l
                    T[tuple(k)]+=z*comb(A,r0)*comb(B,r1)
    return {k:Mat([[v[m]]for m in range(N+1)])for k,v in T.items()if v}


def timer(tag=(2,0),N=8):
    W,B=source281(data((281,)))
    A=expanded(W,tag,N)
    return push(A,N=N)


def unpack_matrix(B):
    return Mat([[Q(v)for v in row]for row in B])


def pack_matrix(M):
    return [[str(q)for q in row]for row in M.tolist()]


def canonical(D,C,A):
    assert [pp(k)for k in Set(D).keys]==[x,x-1,x+1]
    lo=[min(k[i]for k in A)for i in range(3)]
    n=next(iter(A.values())).nrows()
    U=defaultdict(lambda:zero(n,C.nrows()))
    for (i,j,k),v0 in A.items():
        for w in range(j-lo[1]+1):
            for e in range(k-lo[2]+1):
                U[i+w+e]+=v0*(comb(j-lo[1],w)*(-1)**(j-lo[1]-w)*comb(k-lo[2],e))
    U={k:M for k,M in U.items()if M}
    print('common',lo,min(U),max(U),flush=True)
    P=join(*U.values())
    last=0
    X,Y,Z=(D[fkey(w)]for w in (x,x-1,x+1))
    while True:
        B,m=P.rref()
        V=rows(B,range(m))
        print('rank',m,(V*Y).rank(),flush=True)
        if m==last:break
        last=m
        P=join(V,V*X,V*Y,V*Z)
    L=pivot(V,m)
    return dict(lo=lo,basis=pack_matrix(V),C=pack_matrix(V*C),
                matrices=[pack_matrix(columns(V*T,L))for T in (X,Y,Z)],
                rows={str(k):pack_matrix(columns(M,L))for k,M in U.items()})


def save(tag,N):
    build.mkdir(exist_ok=True,parents=True)
    path=build/f'row_{tag[0]}{tag[1]}_{N}.json.gz'
    if path.exists():return
    p=canonical(*timer(tag,N))
    with gzip.open(path,'wt',encoding='utf8')as f:json.dump(p,f)
    return p


def finite_rows():
    tags=((2,0),(3,1),(1,1),(2,1))
    W,B=source281(data((281,)))
    bval=Q(43,1000)
    T=defaultdict(lambda:zero(4,1))
    for j,tag in enumerate(tags):
        A=expanded(W,tag,0,bval)
        for k,y in A.items():T[k][j,0]=y[0,0]
    D,C,A=push(T,N=8,bval=bval)
    bulk=json.load(gzip.open(build/'row_20_14.json.gz','rt',encoding='utf8'))
    V=unpack_matrix(bulk['basis'])
    ix=pivot(V,V.nrows())
    for j,tag in enumerate(tags):
        z={k:rows(M,[j]) for k,M in A.items()}
        p=canonical(D,C,z)
        U=unpack_matrix(p['basis'])
        assert columns(U,ix)*V==U
        path=build/f'row_{tag[0]}{tag[1]}_fixed.json.gz'
        with gzip.open(path,'wt',encoding='utf8')as f:json.dump(p,f)


if __name__=='__main__':
    import sys
    save(tuple(map(int,sys.argv[1:3])),int(sys.argv[3]))
