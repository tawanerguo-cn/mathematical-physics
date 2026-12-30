"""Direct comparison of matrix polynomial transport with conventional IBP."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(930)
from v20rnags00_first_check import value
from v20rnags00_beta import *
from v20rnags00_second import second,Reduction
from v20stage import join
from collections import defaultdict

def test():
    order=beta_plan(2,0)[-1]
    D=connection(Pack(triangle,(),0,7))
    K=mzv(6);L0=Stage(D,order)
    D,C=L0.advance(join(K.base,K.base),K,True)
    K=mzv(5);C=columns(C,range(K.r))
    L=Stage(D,order[1:])
    H,U=L.advance(C,K,False)
    R=Reduction(L,5)
    assert L.n==4 and L.s==4
    A={}
    for t,(j,n)in enumerate(((0,-2),(0,0),(0,-1),(1,-2),(2,-3),(3,-4))):
        x=[0]*R.x.n
        x[R.act[j]]=n
        x[R.hold[0][0]]=t%2
        A[tuple(x)]=Mat([[Q(2*(t-i)+m,t+i+m+1)for m in range(L.n)]for i in range(6)])
    T=defaultdict(dict)
    for k,M in A.items():
        for i,n,(q,e)in R.split(k):
            T[i,n][e]=T[i,n].get(e,Mat(6,L.n))+M*q
    X=second(T,L,R,6)
    Z=strong(A,L,6,1,True)
    for j in (0,1,3):
        point=tuple(Q(2+j+i,5+2*i)for i in range(5))
        x=value(X,H,point)
        z=value(Z,H,point)
        assert x==z,(x,z)
    atomic(results/'v20rnags00_second_check.json',dict(input=len(A),polynomial=len(X),matrix=len(Z),equalities=18*L.E.ncols()))
    report('second matching',len(A),len(X),len(Z),18*L.E.ncols())
if __name__=='__main__':test()

