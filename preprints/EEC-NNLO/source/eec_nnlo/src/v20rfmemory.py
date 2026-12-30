"""Collect the high-dimensional rational form before local branching.
Adapted from v20r01pent_horner. This version consumes A and bounds the
size of the iterator unpacking the result. A matrix entry is encoded by one spectator exponent, never multiplied
with another entry. Horner ordering keeps common polynomial factors out
of each partial sum for as long as possible."""
from collections import defaultdict
from flint import fmpq_mpoly_ctx as Ctx,fmpq_mat as Mat
from v20rayform import fkey,ring,Set
from time import monotonic
import psutil

def compress(A,D,order,show=True):
    st=monotonic()
    K=Set(D)
    axis=[K.lookup.get(fkey(ring().gens()[i]))for i in order]
    if None in axis:return A
    n=len(order)
    C=Ctx.get(tuple('a'+str(i)for i in range(n))+('entry',))
    v=next(iter(A.values()))
    nr,nc=v.nrows(),v.ncols()
    p=[]
    for k in K.keys:
        B=defaultdict(int)
        for d,c in k:B[tuple(int(d[i])for i in order)+(0,)]+=c
        p.append(C.from_dict(dict(B)))
    lo=[min(k[i]for k in A)for i in range(K.n)];hi=[max(k[i]for k in A)for i in range(K.n)]
    rest=sorted((i for i in range(K.n)if i not in axis and lo[i]!=hi[i]),
                key=lambda i:(len(p[i]),hi[i]-lo[i]),reverse=True)
    if not rest:return A
    terms=defaultdict(list)
    for k,h in A.items():
        terms[tuple(k[i]for i in rest)].append((tuple(k[i]-lo[i]for i in axis),h))
    if show:print('fold',n,len(A),len(terms),len(rest),round(monotonic()-st,2),flush=True)
    A.clear()
    def rec(t,parts):
        if t==len(rest):
            assert len(parts)==1
            X={}
            for d,h in parts[0][1]:
                for k,q in enumerate(h.entries()):
                    if q:X[d+(k,)]=q
            parts[0][1].clear()
            return C.from_dict(X)
        i=rest[t]
        groups=defaultdict(list)
        for k,x in parts:groups[k[t]].append((k,x))
        z=C.constant(0);last=max(groups)
        for j in sorted(groups,reverse=True):
            if z and j!=last:z*=p[i]**(last-j)
            z+=rec(t+1,groups[j])
            last=j
        if z and last!=lo[i]:z*=p[i]**(last-lo[i])
        return z
    G=rec(0,list(terms.items()));del terms
    if not G:return {}
    for i,x in enumerate(p):
        if i in axis or len(x)<2:continue
        while lo[i]<0:
            q,r=divmod(G,x)
            if r:break
            lo[i]+=1;G=q
    H={}
    for pos in range(len(G)):
        e,v=G.monomial(pos),G.coefficient(pos)
        d=lo.copy()
        for i,j in zip(axis,e):d[i]+=int(j)
        k=tuple(d)
        if k not in H:H[k]=Mat(nr,nc)
        i,j=divmod(int(e[-1]),nc)
        H[k][i,j]=v
    if show:print('folded',n,len(G),len(H),psutil.Process().memory_info().rss//1048576,round(monotonic()-st,2),flush=True)
    return H

from v20rfringfast import *
import hashlib, gzip
def checkpoint(D,E,order,face):
    h=hashlib.sha256()
    def put(v):h.update((str(v)+'\n').encode('ascii'))
    put(('v1',order,face))
    for k in sorted(D):put((k,D[k].tolist()))
    for k in sorted(E):put((k,E[k].coeffs()))
    path=results.parent/'build'/'v20rfstage'
    path.mkdir(exist_ok=True,parents=True)
    return path/(h.hexdigest()+'.gz')
def dump0(path,A,flags):
    t=path.with_suffix('.part')
    with gzip.open(t,'wt',encoding='ascii',compresslevel=1,newline='\n')as f:
        v=next(iter(A.values()))
        print(len(A),len(next(iter(A))),v.nrows(),v.ncols(),*map(int,flags),file=f)
        for k,y in A.items():print(*k,*y.entries(),file=f)
    t.replace(path)
def load0(path):
    with gzip.open(path,'rt',encoding='ascii')as f:
        n,d,a,b,*flags=map(int,f.readline().split())
        out={}
        for p in f:
            row=p.split()
            out[tuple(map(int,row[:d]))]=Mat(a,b,list(map(Q,row[d:])))
    assert len(out)==n
    return out,flags
def memory(D,E,order,face=None,show=True,limit=1300000,upto=4):
    ctx.cap=15
    d=len(order)+int(face is not None);N=d+1;cap=N+1
    Z=mzv(N);C=Z.base
    if face is not None:C=join(Z.base,zero(1,Z.r))
    path=checkpoint(D,E,order,face)
    flags=[]
    if path.exists():
        A,flags=load0(path)
        print('checkpoint',path.name,len(A),list(flags),mem(),flush=True)
        for i,drop in enumerate(flags):
            L=Stage(D,order[i:])
            D,C=L.advance(C,Z,bool(drop))
    elif face is None:A=vectors(E,N)
    else:A={k:Mat([[p[i]if j==face else 0 for j in range(2)]for i in range(N+1)])for k,p in E.items()}
    signed=False
    st=monotonic()
    for i in range(len(flags),len(order)):
        if not A:return {}
        j=order[i];z=len(order)-i
        if z==3 and len(A)>900:
            if not path.exists():
                print('save',path.name,len(A),mem(),flush=True)
                dump0(path,A,flags)
            A=compress(A,D,order[i:],show)
            if not A:return {}
        L=Stage(D,order[i:])
        k=Set(D).lookup.get(L.x0)
        drop=k is None or all(u[k]>=0 for u in A)
        flags.append(drop)
        if show:print('stage',j,L.n,len(A),L.s,drop,mem(),round(monotonic()-st,2),flush=True)
        if i+1==len(order)and any(c!=1 for u in L.flags for k,c in u):
            signed=True
            L.E=eye(L.dim);L.out=zero(L.dim,1)
            L.outconn={f:None for f in D if not deg(f)[j]}
        else:D,C=L.advance(C,Z,drop)
        if z>=upto and len(A)>100:
            A=native(A,L,N,1,show,limit,0,True)
        else:A=strong(A,L,cap,1,show)
    if not signed:
        for k in A:
            for u,f in zip(k,Set(D).keys):
                if u:assert len(f)==1,(u,pp(f))
    h=sum(A.values(),zero(cap,L.dim if signed else C.nrows()))
    if not h:return {}
    V=finish(L,C,Z,h,show=show)if signed else coefficients(h,C,Z,N)
    return {str(j):str(q)for j,q in normalise(V,d).items()if q}

if __name__=='__main__':
    from v20rfseven_guard import install
    install(1220)
    for arg in sys.argv[1:]:
        i,c=map(int,arg.split('-'))
        group(i,c,engine=memory)
