"""Exact-point checks of the two reflection pairs and the contracted boxes."""
if __name__=='__main__':
    import v20rfseven_guard as guard
    guard.install(930)
    assert guard.keep
from v20rfp68 import *
from math import prod
from v20rayform import Set


def mon(z,p):return prod((a**t for a,t in zip(z,p)if t),start=Q(1))


def evaluated(D,A,g):
    X=Set(D)
    z=[sum(c*mon(g,d)for d,c in k)for k in X.keys]
    def vec(M):return Poly(M.entries())
    v=sum((mon(z,u)*vec(M)for u,M in A.items()),start=Poly())
    return mon(z,[int(D[k][0,0])for k in X.keys]),v


def compare(C,j,D,A,piv):
    X,B=p.packface(N,E,j,paired(C,j),piv)
    print('compare',j,piv,len(A),len(B),flush=True)
    for i in [2,5,8]:
        y=[Q(k+i+1,int(k*1.3)+3)for k in range(12)]
        assert evaluated(D,A,y)==evaluated(X,B,y)
    return 3


def run():
    from v20rfpent65_pack import compact
    c,n=0,-1
    C=p.reduce0(N,p.parent(N,raw(c,n),n))
    for i in range(2):
        for piv in ((0,1)if i==0 else (1,10)):
            D,A=compact(N,E,i,paired(C,i),piv,False)
            compare(C,i,D,A,piv)
    print('packed checks passed',flush=True)


if __name__=='__main__':run()
