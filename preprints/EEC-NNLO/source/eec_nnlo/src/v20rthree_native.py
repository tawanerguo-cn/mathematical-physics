"""Exact integer transport. With T clearing the transition matrix denominators,
M clearing the nonzero m, H=M*T, row j of each working table is scaled by
D*H^j, and G_j by D*H^j/T. D clears all input denominators. This makes
G_j=(M/m)*(Y_{j-1}-G_{j-1}*(T W)) and each outgoing matrix action integral.
"""
from functools import lru_cache
from pathlib import Path
from math import lcm,comb
from collections import defaultdict
import ctypes,gc,io,os,shutil,time,zlib
import v20rhard_fast as F
from v20rhard_compact import shrink,shifts
from v20rthree_blocks import relation,lattice

root=Path(__file__).resolve().parents[1]
path=root/"build"/"v20rthree_integer.dll"


@lru_cache(None)
def driver():
    with os.add_dll_directory(str(Path(shutil.which("g++")).parent)),os.add_dll_directory(str(root/"build/lib/python_flint.libs")):
        lib=ctypes.CDLL(str(path))
    f=lib.transport
    f.argtypes=[ctypes.c_char_p]
    f.restype=ctypes.c_char_p
    release=lib.transport_free
    release.argtypes=[]
    release.restype=None
    def call(src):
        try:
            return f(src)
        finally:
            release()
    return call


def integer(x):
    a=int(x)
    if x!=a:
        raise OverflowError(x)
    return a


def seq(it):
    return " ".join(map(str,it))


def encode_matrix(Y,f):
    if Y is None or not Y:
        return "0"
    t=[(i,j,integer(f*Y[i,j])) for i in range(Y.nrows())for j in range(Y.ncols()) if Y[i,j]]
    return seq([len(t),*(q for z in t for q in z)])


def denom(A):
    return lcm(*(int(x.q) for x in A.entries() if x)) if A is not None else 1


def instructions(R,N,tasks):
    L=R.L
    plans={}
    pending=set(tasks)
    T=M=E=1
    while pending:
        i,n=max(pending,key=lambda t:abs(t[1]+1))
        pending.remove((i,n))
        m=n+1
        if not m:
            P=R.E[i]
            E=lcm(E,denom(P))
            plans[i,n]=(0,None,[(None,0,R.one[1],P)] if P else [])
            continue
        out=[]
        if i:
            c,v=F.power(R.delta[0,i],m)
            P=R.H0*(-c)
            if P:
                out.append((None,0,v,P))
        else:
            for (v,a),P in R.ends(n>=0,abs(m),0).items():
                if a<=N and P:
                    out.append((None,a,v,P if n>=0 else -P))
        for j,U in enumerate(L.M):
            if i==j or not U:
                continue
            d=[0]*R.s
            d[i]=m
            d[j]=-1
            for a,u,(c,r)in R.frac(tuple(d)):
                if (a,u)==(i,n):
                    assert m>0 and c==1 and not any(r)
                    continue
                assert abs(u+1)<abs(m) and (a,u)not in plans
                out.append(((a,u),0,r,U*(-c)))
                pending.add((a,u))
        W=L.right if n>=0 else L.M[i]
        T=lcm(T,denom(W),*(denom(t[-1]) for t in out if t[0] is not None))
        E=lcm(E,*(denom(t[-1]) for t in out if t[0] is None))
        M=lcm(M,abs(m))
        plans[i,n]=(m,W,out)
    ids={v:i for i,v in enumerate(plans)}
    ids[None]=len(plans)
    text=[]
    for m,W,out in plans.values():
        text.append(seq([M//m if m else 0,len(out),encode_matrix(W,T)]))
        for t,j,v,P in out:
            fac=T if t is not None else T*E if m else E
            text.append(seq([ids[t],j,*v,encode_matrix(P,fac)]))
    return text,ids,integer(M*T),E


def principal(R,d):
    """Taylor formula at each finite pole and the polynomial part at infinity.
    No recursion over all lower denominator degrees is needed."""
    def terms(i,degree,infty):
        rows=[(0,R.one)]
        for j,power in enumerate(d):
            if j==i or not power:
                continue
            delta=R.delta[i,j]
            ops=[]
            for k in range(1+(min(power,degree) if power>=0 else degree)):
                c=comb(power,k)if power>=0 else (-1)**k*comb(k-power-1,k)
                q,v=F.power(delta,k if infty else power-k)
                ops.append((c*q,v))
            rows=[(r+k,F.mul(v,w))for r,v in rows
                  for k,w in enumerate(ops[:degree-r+1])]
        for r,h in rows:
            yield i,degree-r if infty else d[i]+r,h
    for i,k in enumerate(d):
        if k<0:
            yield from terms(i,-k-1,False)
    if sum(d)>=0:
        yield from terms(0,sum(d),True)


@lru_cache(8192)
def split_size(d):
    """Number of Taylor summands before addition of identical Laurent powers."""
    def count(i,degree):
        z=[1]+[0]*degree
        for j,power in enumerate(d):
            if i==j or not power:
                continue
            limit=degree if power<0 else min(power,degree)
            z=[sum(z[max(0,k-limit):k+1])for k in range(degree+1)]
        return sum(z)
    return sum(count(i,-k-1)for i,k in enumerate(d) if k<0)+(count(0,sum(d)) if sum(d)>=0 else 0)


def block(R,N,nc,tab,split,folds,stream=False):
    rules={}
    records=[]
    for k,M in tab.items():
        active=tuple(k[i] if i is not None else 0 for i in R.act)
        code=rules.setdefault(active,len(rules))
        y=[0]*R.y.n
        for j,r in R.hold:
            y[r]=k[j]
        if isinstance(M,bytes):
            records.append(seq([code,*y])+" "+zlib.decompress(M).decode("ascii"))
        else:
            records.append(seq([code,*y,*M.entries()]))
    sets=[split(k)for k in rules]
    subs={(i,n)for q in sets for i,n,c,v in q}
    if not subs:
        return {},0
    plan,ids,H,D=instructions(R,N,subs)
    L=R.L
    m=R.y.n
    K=L.E.ncols()
    header=seq([N+1,nc,L.n,K,m,len(ids)-1,len(rules),len(tab),H])
    U=1
    for r in sets:
        U=lcm(U,*(int(c.q) for i,n,c,v in r))
    D*=U
    initial=[seq([len(r),*(j for i,n,c,v in r for j in (ids[i,n],integer(c*U),*v))]) for r in sets]
    src="\n".join([header,*initial,*plan,*folds,*records])+"\n"
    del records,initial,plan,sets
    out=driver()(src.encode("ascii"))
    del src
    if out.startswith(b"error "):
        if b"dense" in out and len(tab)>1:
            rows=list(tab.items());p=len(rows)//2
            B,h=block(R,N,nc,dict(rows[:p]),split,folds,stream)
            C,g=block(R,N,nc,dict(rows[p:]),split,folds,stream)
            for k,A in C.items():
                F.add0(B,k,A)
            return B,max(g,h)
        raise ArithmeticError(out)
    data=io.BytesIO(out)
    del out
    first=data.readline()
    common,peak=map(int,first.split())
    if stream:
        from v20rthree_flat import parse
        den=tuple(common*D*H**t for t in range(N+1) for i in range(nc))
        assert all(isinstance(d,int) and d>0 for d in den)
        B={}
        for line in data:
            arr=line.split()
            B[tuple(map(int,arr[:m]))]=parse(arr[m:],den,K)
        return B,peak
    den=[common*D*H**t for t in range(N+1) for i in range(nc*K)]
    B={}
    z=F.Q(0)
    for line in data:
        arr=line.split()
        key=tuple(map(int,arr[:m]))
        nums=[F.Q(int(x),d) if x!=b"0" else z for x,d in zip(arr[m:],den,strict=True)]
        B[key]=F.Mat(nc*(N+1),K,nums)
    return B,peak


def native(tab,L,N,nc,show=False,compact=True,limit=2550000,consume=False,pack_at=1200000,stream_at=1200):
    start=time.monotonic()
    R=F.Reduction(L,N)
    incoming=len(tab)
    @lru_cache(72)
    def split(d):
        g=R.one
        for k,v in zip(d,R.powers):
            if k:g=F.mul(g,F.power(v,k))
        if R.frac.cache_info().currsize>420:
            R.frac.cache_clear()
        terms=principal(R,d)if len(d)>=4 or (len(d)==3 and compact and incoming>2500) else R.frac(d)
        return tuple((i,n,*F.mul(g,v))for i,n,v in terms)
    cap=(N+1)*nc*L.n
    pack=consume and (len(tab)*cap>=pack_at or isinstance(next(iter(tab.values()),None),bytes))
    if compact and len(L.order)==2 and len(tab)*cap<1500000:
        # In one remaining variable many partial fractions have identical
        # keys. The native guard still counts actual allocated cells.
        limit=max(limit,60000000)
    elif compact and len(L.order)==3:
        limit=max(limit,4300000)
    blocks=[]
    part={}
    size=0
    def active(k):
        return tuple(k[i] if i is not None else 0 for i in R.act)
    order=sorted(tab,key=active) if L.s>=4 or (L.s==3 and len(tab)>2500) else tab
    for k in order:
        y=tab[k]
        if not y:
            continue
        if pack and not isinstance(y,bytes):
            y=tab[k]=zlib.compress(seq(y.entries()).encode("ascii"),1)
        p=active(k)
        cost=split_size(p)*cap
        if part and size+cost>limit:
            blocks.append(part)
            part={}
            size=0
        part[k]=y
        size+=cost
    if part:
        blocks.append(part)
    del order
    if pack:
        gc.collect()
    peak=0
    full={}
    folds=[]
    d4=compact and len(L.order)==4 and R.y.n==8 and L.s==4
    d5=compact and len(L.order)==5 and R.y.n==12 and L.n==2
    stream=consume and ((d4 and L.n>=4 and len(tab)>=stream_at) or (d5 and len(tab)>=65000))
    release=stream or (consume and len(L.order)==3 and incoming>50000)
    spool=None
    if compact and len(L.order)<=3 and R.y.n>1:
        for j,ops in sorted(shifts(R.y.keys),reverse=True):
            (p,a),(q,b)=ops
            assert p==q==1 and a[j]==b[j]==-1
            folds.append(seq([j,*a,*b]))
    folds.insert(0,str(len(folds)))
    rel=relation(R) if compact and L.s>2 else ()
    def reduce_size(W):
        for item in rel:
            if len(W)>100:
                W=lattice(W,item)
        return shrink(W,R.y.keys,len(L.order)-1)
    for num,chunk in enumerate(blocks):
        if F._process.memory_info().rss>490<<20:
            gc.collect()
        F.memory_guard()
        try:
            B,a=block(R,N,nc,chunk,split,folds,stream)
        except OverflowError as err:
            if release and num:
                # Previous chunks have already been consumed. Subdivide
                # from the original coefficient table, never a suffix.
                raise F.DenseStage(("integer scale",L.j,num))from err
            if pack:
                for k,buf in tab.items():
                    if isinstance(buf,bytes):
                        tab[k]=F.Mat((N+1)*nc,L.n,list(map(F.Q,zlib.decompress(buf).decode("ascii").split())))
            raise
        peak=max(peak,a)
        if stream:
            from v20rthree_pack import absorb
            if spool is None and len(full)>100000 and F._process.memory_info().rss>(380<<20):
                from v20rthree_flat import Spool
                spool=Spool(root/"build")
                for row in full.values():
                    row.spill(spool)
            absorb(full,B,spool)
        else:
            for k,v in B.items():
                F.add0(full,k,v)
        if release:
            for k in chunk:
                tab.pop(k)
            chunk.clear()
        del B
        # Avoid retaining all transient Laurent coordinates on three- and
        # four-axis pushforwards. This is an exact change of rational basis.
        if not stream and compact and len(L.order) in (4,5) and (num+1)%(3 if d4 else 5)==0 and len(full)>(15000 if d4 else 38000):
            full=reduce_size({k:v for k,v in full.items()if v})
        if show and len(blocks)>5 and ((num+1)%5==0 or d4):
            print("native block",num+1,len(blocks),len(full),round(time.monotonic()-start,2),
                  "MiB",F._process.memory_info().rss//1048576,flush=True)
    count=len(full)
    if stream:
        from v20rthree_pack import finish
        W=finish(full,rel,R.y.keys,(N+1)*nc,L.E.ncols(),show=show)
        if spool is not None:
            if show:
                print("temporary rows MiB",spool.size//1048576,flush=True)
            spool.close()
    else:
        W={k:v for k,v in full.items()if v}
        if compact and len(W)>200:
            W=reduce_size(W)
    if show:
        print("native",L.j,len(blocks),peak,count,len(W),round(time.monotonic()-start,2),flush=True)
    R.frac.cache_clear();R.ends.cache_clear();R.red.cache_clear()
    split.cache_clear()
    R.frac=R.ends=R.red=None
    return W,peak//cap


def compare(key):
    import v20rthree_push as P
    P.R.ctx.cap=18
    raw,_=P.Z.prepare([key])
    polys=P.Z.create_polys(raw[key])
    V=P.cached_branch(polys,P.Z.orbits()[key]["paths"][0])
    def step(tab,L,N,nc,show):
        A=F.transfer(tab,L,N,nc,False,lambda B,k,d:B)
        B=native(tab,L,N,nc,show,False,100000)
        if A[0]!=B[0]:
            k=next(k for k in A[0] if A[0][k]!=B[0].get(k))
            print(k,A[0][k],B[0].get(k),L.M,L.E)
            raise AssertionError((L.j,len(A[0]),len(B[0])))
        return B
    out,profile=F.runbranch(*V[:5],True,step)
    print("exact match",key,profile,flush=True)
    return dict(key=key,profile=profile)


if __name__=="__main__":
    import sys
    for i in sys.argv[1:]:
        compare(int(i))
