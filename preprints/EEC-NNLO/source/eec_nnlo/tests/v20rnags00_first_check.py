"""Compare the scalar first-axis IBP against the full matrix recurrence."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(930)
from v20rnags00_beta import *
from v20rnags00_first import first
from v20rayform import Reduction
from v20stage import join
from math import prod
from functools import lru_cache
def value(A,Y,point):
    m=next(iter(A.values()))
    V=Mat(m.nrows(),m.ncols())
    t=[sum(Q(c)*prod(x**int(e)for x,e in zip(point,u)if e)for u,c in f)for f in Set(Y).keys]
    @lru_cache(None)
    def f(i,d):return t[i]**d
    for p,w in A.items():V+=w*prod(f(i,d)for i,d in enumerate(p)if d)
    return V
def test():
    N=5
    plan=beta_plan(2,0)
    U=Pack(triangle,(),plan[2],7)
    D=connection(U)
    K=mzv(N)
    L=Stage(D,plan[-1])
    Y,H=L.advance(join(K.base,K.base),K,True)
    R0=Reduction(L,N)
    A={}
    for i,(m,h,a) in enumerate([(0,-1,1),(1,0,3),(0,1,3),(1,-3,2),(3,-3,1),(2,-1,3),(1,-4,4),(3,-2,3)]):
        p=U.conv((1,i%4-1,2,i%3,1,-i%5,0,0,0,i%3,m,h,-a),True)
        A[p]=Mat([[Q(i-j+1,j+2),Q(3*i+j-5,7)]for j in range(N+1)])
    X=first(A,L,N)
    Z=strong(A,L,N+1,1,True)
    pts=[tuple(Q(2+j+i,5+2*i)for i in range(5))for j in (0,1,3)]
    for pt in pts:
        x=value(X,Y,pt);z=value(Z,Y,pt)
        assert x==z,(x,z)
    report('matched',len(A),len(X),len(Z))
    atomic(results/'v20rnags00_first_check.json',dict(input=len(A),scalar=len(X),matrix=len(Z),equalities=3*(N+1)*L.E.ncols()))
if __name__=='__main__':test()

