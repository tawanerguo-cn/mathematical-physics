"""Bare K-normalized integrands, combining both powers of the total mass."""
from v20rfseven_rows import *
from v20jseven_run import Solver
from v20jseven_path import paths,check,shifted,squeezed,Set,pp
from v20star import Star,Rat,ctx,plus
from v20fraction import FractionChart
from v20jetsch import gamma
from functools import lru_cache
from math import factorial
import sympy as sy
ctx.cap=14

@lru_cache(None)
def gam(a):
    if a>=1:return Rat(gamma(a).coeffs())
    return gam(a+1)/Rat([a-2,-2])

def data(name,N,reg=False):
    raw=defaultdict(lambda:defaultdict(lambda:defaultdict(Q)))
    nums=defaultdict(Counter)
    for i,I,J,c,items in read(name,N,reg):
        nums[c][i]+=len(items)
        for b,X,D,n,d,r in items:
            raw[c][I,J,tuple(X),tuple(D),r][b]+=Q(n,d)
    return nums,{c:{k:Rat([B[t]for t in range(max(B)+1)])for k,B in U.items()}for c,U in raw.items()}

class Chart:
    def __init__(self,p,K,kind='star'):
        self.kind=kind
        self.R=R=(FractionChart if kind in ('fraction','squeeze')and len(p)==2 else Star)((7,15),p,K)
        self.p=p;self.K=K
        self.adjust=lru_cache(None)(self._adjust)
        self.rational=lru_cache(None)(self._rational)
    def _adjust(self,I,J,t):
        R=self.R
        a=2-len(I)
        return R.K.product([(R.norm,t),(R.total,a),(R.alpha,a)]+[(q,1-J.count(m))for m,q in zip(self.K,R.add)])
    def _rational(self,I,J,X,D):
        R=self.R
        A=len(I)-sum(D)
        c0,u=R.bare(X,D,A-3)
        c1,v=self.adjust(I,J,degree(I,J,X))
        return plus(u,v),c0*c1*gam(A),R.angavg(D,A-3)
    def expression(self,X):
        T=defaultdict(Rat)
        for (I,J,W,D,r),y in X.items():
            assert not r
            u,t,V=self.rational(I,J,W,D)
            b=t*y
            for v,m in V.items():T[plus(u,v)]+=b*m
        return {k:w for k,w in T.items()if w}
    def lean(self,T):
        import copy
        R=copy.copy(self.R)
        D,E=R.lean(T)
        if self.kind=='shift':D,E=shifted(R,D,E)
        if self.kind=='squeeze':D,E=squeezed(D,E,self.p,R.vars)
        var=tuple(sorted(R.vars))
        return D,E,var

def calc(name,N,c=None,kind=None):
    q=manifest(N)['groups'][name]
    p=tuple(q['p']);K=tuple(q['K'])
    assert not cycle(p)
    nums,U=data(name,N)
    kind=kind or ('fraction'if 4 in p and len(p)==2 else 'star')
    R=Chart(p,K,kind)
    start=time.time()
    for cc,X in sorted(U.items()):
        if c is not None and cc!=c:continue
        T=R.expression(X)
        D,E,var=R.lean(T)
        V=paths(D,var)
        order=V[0][1] if V else tuple(i for i in var if i!=0)
        audit=check(D,E,order)
        print('group',name,cc,len(X),len(T),len(E),round(time.time()-start,2),audit,V[:1],flush=True)
        yield cc,nums[cc],D,E,var,V,audit
if __name__=='__main__':
    N=int(sys.argv[1])
    for name in sys.argv[2:]:
        for c,t,D,E,var,V,a in calc(name,N):pass

