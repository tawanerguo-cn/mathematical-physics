"""Single-colour transport with exact checkpoints between consecutive axes."""
from pathlib import Path
from itertools import islice
import gc,gzip,json,os,time,zlib
import sympy as sy
import v20rhard_fast as F
from v20rthree_push import fast_step


def store(path,history,profile,A):
    tmp=path.with_suffix(".part")
    v=next(iter(A.values()))
    if isinstance(A,Packed):
        nk=A.cols
        nr=len(zlib.decompress(v).split())//nk
    else:
        nr,nk=v.nrows(),v.ncols()
    with gzip.open(tmp,"wt",encoding="ascii",compresslevel=1)as f:
        print(json.dumps([history,profile,nr,nk,len(A)]),file=f)
        for k,Y in A.items():
            values=zlib.decompress(Y).decode("ascii")if isinstance(A,Packed)else " ".join(map(str,Y.entries()))
            print(" ".join(map(str,k))+"|"+values,file=f)
    os.replace(tmp,path)


class Packed(dict):
    """An exact ASCII rational matrix per key. Leading zero rows are shared."""
    def drop(self,skip):
        n=skip*self.cols
        for k,v in self.items():
            rem=zlib.decompress(v).split(None,n)[-1]
            self[k]=zlib.compress(rem,1)


def load(path,packed=False,limit=1200000,span=None):
    if packed:
        with gzip.open(path,"rb")as f:
            history,profile,nr,nk,count=json.loads(f.readline())
            if nr*nk*count>=limit and nk>1 and (count>4000 or limit==0):
                out=Packed()
                out.skip=nr-1
                out.cols=nk
                a,b=span or (0,count)
                assert 0<=a<=b<=count
                for line in islice(f,a,b):
                    k,v=line.rstrip().split(b"|")
                    out[tuple(map(int,k.split()))]=zlib.compress(v,1)
                    if out.skip:
                        for j,q in enumerate(v.split(None,nk*out.skip)[:-1]):
                            if q!=b"0":
                                out.skip=j//nk
                                break
                assert len(out)==b-a
                return history,profile,out
    with gzip.open(path,"rt",encoding="ascii")as f:
        history,profile,nr,nk,count=json.loads(f.readline())
        out={}
        a,b=span or (0,count)
        assert 0<=a<=b<=count
        for line in islice(f,a,b):
            k,v=line.split("|")
            out[tuple(map(int,k.split()))]=F.Mat(nr,nk,list(map(F.Q,v.split())))
        assert len(out)==b-a
    return history,profile,out


def single(D,S,s,order,fused,col,path=None,resume=False,threshold=365,precomputed=None):
    """Same normalization as runbranch, with a scalar colour basis.
    On restart, rebuild just the connection and period matrices, using the
    recorded choices of skipped rows and the zero-root projection."""
    N=len(order)+s
    assert N<=8 and set(S)<={col}
    Z=F.mzv(N)
    C=Z.base
    t=time.monotonic()
    if resume or precomputed:
        from v20rthree_native import path as library
        src,span=(path,None)if resume else precomputed
        history,profile,A=load(src,packed=library.exists(),span=span)
    else:
        profile=[]
        history=[]
        A={}
        for k,p in S.get(col,{}).items():
            if p:
                y=F.Mat(N+1,1,[p[i]for i in range(N+1)])
                if y:
                    A[k]=y
    count=len(history)
    for i,j in enumerate(order):
        if not A:
            return {},profile
        L=F.Stage(D,order[i:])
        if i<count:
            skip,drop=history[i]
        else:
            skip=0
            if isinstance(A,Packed):
                skip=A.skip
                if skip:
                    A.drop(skip)
            elif i:
                while skip<N and not any(M[skip,k] for M in A.values()for k in range(M.ncols())):
                    skip+=1
                if skip:
                    A={k:F.rows(M,range(skip,N+1))for k,M in A.items()}
            idx=F.Set(D).lookup.get(L.x0)
            drop=idx is None or all(u[idx]>=0 for u in A)
            history.append([skip,drop])
        if skip:
            N-=skip
            Z=F.mzv(N)
            C=F.columns(C,range(Z.r))
            if not C:
                return {},profile
        D,C=L.advance(C,Z,drop)
        if i<count:
            continue
        F.memory_guard()
        A,n=fast_step(A,L,N,1,show=True,consume=True)
        profile.append((L.n,L.s,C.nrows(),n,len(A)))
        gc.collect()
        mem=F._process.memory_info().rss//1048576
        print("stage",j,profile[-1],round(time.monotonic()-t,2),"MiB",mem,flush=True)
        large=len(order)-i>=4 and len(A)*C.nrows()*(N+1)>1800000
        if A and path and i+1<len(order) and (mem>threshold or large):
            store(path,history,profile,A)
            print("axis checkpoint",len(history),path.name,flush=True)
            raise SystemExit(72)
    V=sum(A.values(),F.zero(N+1,C.nrows()))
    W=F.coefficients(V,C,Z,N)
    if fused:
        J=F.correction(N)
        W=[sum(W[k]*J[t-k]for k in range(t+1))for t in range(N+1)]
    return {col:{j-N:sy.expand(v)for j,v in enumerate(W)if sy.expand(v)}},profile
