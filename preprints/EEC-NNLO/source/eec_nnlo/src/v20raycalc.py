from v20rayform import *
from v20kq import expgen
import sympy as sy

def run_case(I,p,J,order,Z,N,override=None,show=False,drop=True,col=3,scale=False,fast=True,compact=False):
    D={k:exact(u)for k,u in (scaled if scale else initial)(I,p,J).items()}
    X=Set(D)
    A=X.input(I,p,J,order,col,scale=scale)if override is None else override(X)
    A=vectors(A,N)
    assert N>=Z.N
    C=Z.base
    since=time.monotonic()
    for i,j in enumerate(order):
        L=Stage(D,order[i:])
        if show:print(j,'in',L.n,len(A),'tot',L.s,L.flags,flush=True)
        k=Set(D).lookup.get(L.x0)
        skip=drop and (k is None or all(u[k]>=0 for u in A))
        D,C=L.advance(C,Z,skip)
        if fast and A:
            from v20raypush import forward
            A=forward(A,L,show)
        else:
            A=Reduction(L,N).integrate(A,show)
        if compact and len(A)>100:
            from v20raycompress import common
            A=common(A,D,show)
        if show:print(j,'out',C.nrows(),len(A),'time',round(time.monotonic()-since,1),flush=True)
    for k,r in A.items():
        for n,f in zip(k,Set(D).keys):
            if n:assert len(f)==1,(k,pp(f))
    vec=sum(A.values(),zero(N+1,C.nrows()))
    assert all(not t for row in vec.tolist()[:N-Z.N]for t in row),'insufficient zeta weight'
    return coefficients(vec,C,Z,N)

@lru_cache(None)
def pref(N):
    # exp(-3 EulerGamma b) Gamma(1-2b)/((1+b)(1+2b)Gamma(1+b)).
    g=expgen(lambda j:2**j-(-1)**j,N)
    return [sy.expand(8*sum(g[i]*(-1)**(j-i)*(2**(j-i+1)-1)for i in range(j+1)))for j in range(N+1)]

def normalise(V,d):
    """Return Laurent coefficients in b with first power -(d+1)."""
    w=pref(len(V)-1)
    return {j-d-1:sy.expand(sum(V[i]*w[j-i]for i in range(j+1)))for j in range(len(V))}
def test(N=6):
    from v20jetsch import Poly
    I=(7,15);p=();J=(3,11,7);path=(4,2,3,0)
    def sample(X):
        x,y,r,s,u=ring().gens()[:5];S=x+y+r+s;T=x+y+r
        # du dx dr ds at fixed y=1.
        v,key=X.product([(T,1),(S,1),(S+u*T,-2),(x,-1),(r,-1),(s,-1)])
        return {key:Poly([v])}
    z=MZV(N);m=run_case(I,p,J,path,z,N,sample,True)
    a=expgen(lambda j:2*(-4)**j+(-5)**j+2*(-1)**j-(-8)**j-(-7)**j,N)
    ref=[sy.expand(sy.Rational(7,10)*sum(a[:j]))for j in range(N+1)]
    print(m,ref)
    assert all(sy.expand(x-y)==0 for x,y in zip(m,ref))
if __name__=='__main__':test()
