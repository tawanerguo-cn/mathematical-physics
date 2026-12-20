"""Remove the apparent crossing y=1 after the penultimate energy integration."""
from v20backgap12_compress import *
from v20backrrone_half import Half
from v20stage import projector
from v20rayform import iszero
Z=Half()
class Crossing(Stage):
    def boundary(self,C,Z):
        poles={x:i+1 for i,x in self.flags[0]}
        assert set(poles)=={-1,1}
        I=poles[-1];J=poles[1]
        M0,M1,M2=self.M[0],self.M[I],self.M[J]
        H,W=Z.integrals(M0,M1,C,M2,True)
        assert not M1*H
        F,B=Z.integrals(M1,-self.right,H,M2,False)
        Y=[None]*3
        Y[0]=W[0]-B[1]+self.D0*C
        Y[I]=W[1]+B[0]-B[1]
        Y[J]=W[2]+B[2]-B[1]
        q=self.D1*F
        V=join(*[y-q for y in Y],*([self.P1*F]if self.r1 else []))
        assert self.H0*V==self.P0*C
        return V

def finish(D,C,V,order,N,verbose=False):
    L=Crossing(D,order)
    L.E=eye(L.dim)
    L.out=zero(L.dim,1)
    L.outconn={}
    t={c:sum(forward(tab,L).values(),zero(N+1,L.dim))for c,tab in V.items()}
    if verbose:print('valuation',[[i for i,p in enumerate(a.tolist())if any(p)]for a in t.values()],flush=True)
    assert all(not any(row)for x in t.values()for row in x.tolist()[:N-4])
    A=Mat(C.nrows(),12)
    for i,row in enumerate(C.tolist()):
        for j,u in enumerate((1,6,1,36)):A[i,j]=row[j]*u
    W=L.boundary(A,Z)

    return {c:T*W for c,T in t.items()}
class CrossBackend(Half):
    def translate(self,X,N):return X
