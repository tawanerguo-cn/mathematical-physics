"""Specialize the unintegrated parameters as a support diagnostic."""
from v20rvjet_d2 import *
from copy import copy
def probe(e,T,params=(3,4,7,3,11,5,1)):
    E=copy(e)
    E.coef=[]
    @lru_cache(None)
    def scalar(i):
        v=Q(P[i](*params));assert v,P[i]
        return v
    @lru_cache(None)
    def ev(p):
        return prod((scalar(i)**m for i,m in p),start=Q(1))
    E.diff=lambda i,j:(e.diff(i,j)[0]*ev(e.diff(i,j)[1]),())
    for V,W,u,p in e.coef:E.coef.append((C.constant(int(V(*params))),C.constant(int(W(*params))),u*ev(p),()))
    F={}
    for (p,k),v in T.items():
        q=tuple((i,m)for i,m in p if degrees[i][e.var])
        r=tuple((i,m)for i,m in p if not degrees[i][e.var])
        addterm(F,(q,k),v*ev(r))
    X=Euler(E)
    try:T=X.run(F)
    except ValueError as err:
        print(err,flush=True)
        for i,w in enumerate(e.poles):
            W=X.raw.get(i,{})
            if W:
                G=Mat(8,e.n)
                for (p,k),v in W.items():
                    assert not p
                    for h,y0 in enumerate(v.coeffs()):G[h,k]+=y0
                print(str(w),e.M[i].rank(),stack([e.M[i],G],e.n).rank(),flush=True)
        return None
    print('probe',shape(T),flush=True)
    return T
if __name__=='__main__':
    G=chain2()
    T=load(G[0])
    probe(G[1],T)

