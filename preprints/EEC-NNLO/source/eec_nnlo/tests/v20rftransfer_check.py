"""Compare endpoint node transfer with the direct rational recursion."""
from v20rfringfast import *
from v20rfseven_guard import install
def test(show=False):
    S=TCycle((13,15),(13,),1)
    D=S.D;N=8;Z=mzv(N);C=Z.base
    nt=0
    for i,j in enumerate(S.active[:-1]):
        L=Stage(D,S.active[i:])
        D,C=L.advance(C,Z,j not in [2,3,8])
        R=Reduction(L,N)
        A={}
        for m in (-7,-3,-1,0,3,6):
            k=[0]*R.x.n
            k[R.act[0]]=m
            k[R.act[1]]=int(m<0)
            M=Mat(N+1,L.n)
            for a in range(min(L.n,6)):
                M[0,a]=Q(2*a+3,7)
                M[4,a]=Q(5*a+1,6)
            A[tuple(k)]=M
        Y=R.integrate(A)
        def split(d):
            t=R.one
            for k,o in zip(d,R.powers):
                if k:t=mul(t,power(o,k))
            return tuple((i,n,*mul(t,v))for i,n,v in R.frac(d))
        B,mem0=fast.block(R,N,1,A,split,['0'])
        assert B==Y,(i,j,len(B),len(Y))
        nt+=len(Y)
        if show:print('match',j,len(Y),mem0,flush=True)
    return nt
if __name__=='__main__':
    install(750)
    print('verified rows',test(True))
