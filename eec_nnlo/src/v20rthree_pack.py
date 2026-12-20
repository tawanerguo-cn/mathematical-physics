"""Exact packed coefficient rows for the largest four-to-three-axis transfers."""
import time,zlib
from collections import defaultdict
from math import comb
import v20rhard_fast as F
from v20jthirteen_fast import sums
from v20rthree_blocks import lattice
from v20rthree_flat import Cell,Vector


class Row:
    """The only stored data are losslessly compressed FLINT rational strings."""
    __slots__=("data","nr","nc","skip")

    def __init__(self,A):
        self.nr,self.nc=A.nrows(),A.ncols()
        if A:
            entries=A.entries()
            self.skip=next(i for i,x in enumerate(entries)if x)//self.nc
            self.data=zlib.compress(" ".join(map(str,entries)).encode("ascii"),1)
        else:
            self.data=b""
            self.skip=self.nr

    def matrix(self):
        if not self.data:
            return F.zero(self.nr,self.nc)
        return F.Mat(self.nr,self.nc,list(map(F.Q,zlib.decompress(self.data).decode("ascii").split())))

    def __bool__(self):
        return bool(self.data)

    def __add__(self,B):
        if not self:
            return B if isinstance(B,Row)else Row(B)
        if not B:
            return self
        return Row(self.matrix()+(B.matrix() if isinstance(B,Row)else B))

def absorb(full,B,spool=None):
    for k,v in B.items():
        if v:
            full[k]=full[k]+v if k in full else v if isinstance(v,Cell)else Row(v)
            if spool is not None:
                full[k].spill(spool)


def groups(B,indices,limit=45000):
    """Chunk large tables only along exponents left unchanged by the identity."""
    if len(B)>limit:
        for i in indices:
            if min(k[i]for k in B)==max(k[i]for k in B):
                continue
            parts=defaultdict(dict)
            for k,v in B.items():
                parts[k[i]][k]=v
            yield from parts.values()
            return
    yield B


def plane(B,triple):
    """Expand a=b+c within each homogeneous fibre. Unpack each source
    matrix at most once and pack the result only after all additions."""
    a,b,c=triple
    unit=len(next(iter(B)))
    if len(B)>45000:
        parts=list(groups(B,(i for i in range(unit)if i not in triple)))
        if len(parts)>1:
            Y={}
            for part in parts:
                Y.update(plane(part,triple))
            return Y
    X=defaultdict(list)
    for k,v in B.items():
        m=list(k)+[0]
        p=[m[j]for j in triple]
        if unit in triple:
            p[triple.index(unit)]=-sum(p)
        m[a]=m[b]=m[c]=0
        X[tuple(m),sum(p)].append((p,k,v))
    out={}
    for (m,h),group in X.items():
        lo=[min(t[0][i]for t in group)for i in range(3)]
        n=h-sum(lo)
        if n+1>=len(group):
            out.update((k,v)for p,k,v in group)
            continue
        j=min(range(3),key=lambda i:sum(p[i]-lo[i]for p,k,v in group))
        r,s=((1,2),(0,2),(0,1))[j]
        Y={}
        for p,k,v in group:
            A=v.matrix()
            d=p[j]-lo[j]
            for t in range(d+1):
                w=comb(d,t)*(-1 if j and t%2 else 1)
                F.add0(Y,p[s]-lo[s]+t,F.scale(A,w))
        for t,V in Y.items():
            if V:
                K=list(m)
                K[a],K[b],K[c]=lo
                K[triple[r]]+=n-t
                K[triple[s]]+=t
                out[tuple(K[:-1])]=Cell(V) if isinstance(V,Vector) else Row(V)
    return out


def finish(full,relations,keys,nr,nc,show=False):
    """Use binomial identities only along occupied two-dimensional planes."""
    from v20rthree_stage import Packed
    W={k:v for k,v in full.items()if v}
    full.clear()
    start=time.monotonic()
    verbose=show and len(W)>100000
    def report(label):
        if verbose:
            print("packed",label,len(W),round(time.monotonic()-start,2),
                  "MiB",F._process.memory_info().rss//1048576,flush=True)
    report("initial")
    for item in relations:
        if len(W)>100:
            u,v,_,_=item
            parts=groups(W,(i for i,(p,q)in enumerate(zip(u,v))if not p and not q))
            X={}
            for part in parts:
                X.update(lattice(part,item,plane))
            W=X
            del X,part
            report("root difference")
    for triple in sums(keys):
        if len(W)>100:
            W=plane(W,triple)
            report(triple)
    A=Packed()
    A.cols=nc
    A.skip=nr-1
    for k,Y in W.items():
        if Y:
            assert Y.nr==nr and Y.nc==nc
            A[k]=Y.data
            A.skip=min(A.skip,Y.skip)
    return A
