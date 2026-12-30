"""Evaluate the 397 test form on integer shifts, retaining exact Euler-sum directions."""
from v20rmvglobal_period import *
from v20raypush import forward,Set
from v20input import results
import contextlib,io
def setup_probe(N=5):
    Z,L,C,S=exact_setup(397,N)
    with contextlib.redirect_stdout(io.StringIO()):
        E,V=transport(Z,L,C,N)
    bad=[i for i,w in enumerate(E.basis)if w not in Z.basis]
    X=columns(V,bad)
    L.E=eye(L.dim);L.out=zero(L.dim,1);L.outconn={}
    return Z,L,C,S,E,X,bad
def examine(Z,L,C,S,E,X,bad,pows):
    n=Z.N
    H=zero(n+1,1);H[0,0]=1
    ans={pows:H}
    for W in S:
        ans=forward(ans,W)
        if not ans:return []
    U=ans[()]*X
    return [[i+E.w[j],str(E.basis[j]),str(U[i,k])]for i in range(n+1)for k,j in enumerate(bad)if i+E.w[j]<=n and U[i,k]]
def sample(N=5):
    T=setup_probe(N);Z,L,C,S,E,X,bad=T
    print([str(pp(k))for k in Set(S[0].D).keys],flush=True)
    assert [str(pp(k))for k in Set(S[0].D).keys]==['s','r','r + s + 1','y','x','x + 1','x + y + 1','x*s + y*r + y*s','x*s + y*r + y*s + r + s','x*r + x + y + 1']
    forms=[]
    from itertools import product
    for j,m,n in [(0,0,0),(1,0,0),(0,1,0),(0,0,1)]:
        for v,u,w in product((0,-1,1,-2),repeat=3):
            P=(j,m,-j-m,v,u,-1,-u-v-w,-1,0,-1)
            V=examine(*T,P)
            if V:
                print(P,V,flush=True)
                forms.append([P,V])
                if len(forms)>=10:return forms
    return forms
if __name__=='__main__':
    guard(680)
    F=sample()
    print(len(F))
