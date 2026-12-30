"""Memory-bound exact coefficient pages for large intermediate outer products."""
from flint import fmpq_mat as Mat,fmpq as Q
from zlib import compress,decompress
from marshal import dumps,loads

class Sparse:
    __slots__=('n','m','packed')
    def __init__(self,n,m,packed):
        self.n=n;self.m=m;self.packed=packed
    @classmethod
    def from_items(cls,n,m,data):
        # This byte representation exists only in memory. The disk format is JSON.
        return cls(n,m,compress(dumps(data,2),1))
    @classmethod
    def pack(cls,M):
        return cls.from_items(M.nrows(),M.ncols(),
                      [(j,int(c.p),int(c.q))for j,c in enumerate(M.entries())if c])
    def nrows(self):return self.n
    def ncols(self):return self.m
    def items(self):return loads(decompress(self.packed))
    def dense(self):
        v=Mat(self.n,self.m)
        for j,p,q in self.items():v[j//self.m,j%self.m]=Q(p,q)
        return v
    def tolist(self):return self.dense().tolist()

def small_chunk(U,L,size=6500):
    from time import monotonic
    from v20rfseven_fast import fast
    W={}
    t=monotonic()
    while U:
        V={}
        for _ in range(min(size,len(U))):
            k,v=U.popitem()
            V[k]=v.dense() if isinstance(v,Sparse)else v
        H=fast(V,L)
        while H:
            key,val=H.popitem()
            if key in W:val+=W.pop(key).dense()
            if val:W[key]=Sparse.pack(val)
        print('page',len(U),len(W),round(monotonic()-t,2),flush=True)
    return W

