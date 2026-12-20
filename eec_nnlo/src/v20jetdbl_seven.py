from v20mzv import MZV
from functools import lru_cache
import sympy as s
from collections import Counter
from itertools import product
from flint import fmpq_mat as Mat
N=7
@lru_cache(None)
def mzv():
    from moments_euler import indices,letters,stuff,shuffle
    known={():s.S.One,(0,):s.S.Zero,(1,):s.S.Zero}
    for n in range(2,N+1):
        W=[(0,)+w+(1,)for w in product((0,1),repeat=n-2)]
        mat=[]
        def row(d,v=0):
            assert all(w in W or not z for w,z in d.items())
            mat.append([d.get(w,0)for w in W]+[v])
        for i in range(2,n//2+1):
            for u in product((0,1),repeat=i-2):
                u=(0,)+u+(1,)
                for v in product((0,1),repeat=n-i-2):
                    v=(0,)+v+(1,)
                    rhs=known[u]*known[v]
                    row(shuffle(u,v),rhs)
                    row({letters(t):k for t,k in stuff(indices(u),indices(v)).items()},rhs)
        if n>2:
            for u in product((0,1),repeat=n-3):
                u=(0,)+u+(1,)
                d=Counter(shuffle((1,),u))
                d.subtract({letters(t):k for t,k in stuff(indices(u),((1,1),)).items()})
                row(d)
        for u in W:
            v=tuple(1-x for x in u[::-1])
            d=Counter({u:1});d[v]-=(-1)**n
            row(d)
        row({(0,)*(n-1)+(1,):1},-s.zeta(n))
        R,piv=s.Matrix(mat).rref()
        assert tuple(piv)==tuple(range(len(W))),(n,piv,len(W))
        for j,w in enumerate(W):known[w]=s.expand(R[j,-1])
    @lru_cache(None)
    def G(w):
        if w in known:return known[w]
        assert w[-1]==0
        D=shuffle((0,),w[:-1])
        return -sum(d*G(v)for v,d in D.items()if v!=w)/D[w]
    return G


class Seven(MZV):
    def __init__(self):
        from moments_euler import shuffle
        self.N=N
        self.w=[0,2,3,4,5,5,6,6,7,7,7]
        self.basis=[s.S.One,s.pi**2,s.zeta(3),s.pi**4,s.zeta(5),s.pi**2*s.zeta(3),s.pi**6,s.zeta(3)**2,s.zeta(7),s.pi**2*s.zeta(5),s.pi**4*s.zeta(3)]
        self.r=len(self.w)
        self.base=Mat([[1]+[0]*(self.r-1)])
        g=mzv()
        @lru_cache(None)
        def F(w):
            if w and w[0]==1:
                D=shuffle((1,),w[1:])
                return -s.expand(sum(t*F(a)for a,t in D.items()if a!=w))/D[w]
            return s.expand(g(w))
        self.G=F
        self.actions={}
        for k in range(2,N+1):
            for w in product((0,1),repeat=k):
                a=F(w)
                if a:self.actions[w]=self.mult(k,a)
