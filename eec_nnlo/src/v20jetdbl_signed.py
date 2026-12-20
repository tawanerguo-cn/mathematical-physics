"""The last signed ray at u=e/x=1, split using inversion and matched by regularity."""
from v20treecalc import *
from v20star import Star
from v20jetdbl_cut import group,split as split_rows,read
from v20jetdbl_lower import dump

def lastkey(J):
    return ((11,15),(2,3),J)
def setup(J,switch=False):
    key=lastkey(J)
    R=Star(*key)
    items=group(split_rows(read())[0])['one'][key]
    data=[(i,X,D,Q(a,d),0)for c,i,X,D,a,d in items if c==0]
    D,E=R.lean(R.expression(0,data))
    Z=mzv(7);C=Z.base
    order=(3,4,2,9,1,10)if J else(4,2,3,9,1,10)
    if switch:order=order[:-1]+(0,)
    A=vectors(E,8)
    for i,j in enumerate(order):
        L=Stage(D,order[i:])
        k=Set(D).lookup.get(L.x0)
        drop=k is None or all(u[k]>=0 for u in A)
        print('stage',j,L.n,L.s,len(A),drop,L.flags,flush=True)
        if i==5:
            L.E=eye(L.dim);L.out=zero(L.dim,1)
            L.outconn={f:None for f in D if not deg(f)[j]}
        else:D,C=L.advance(C,Z,drop)
        A=forward(A,L)
        print('out',j,C.nrows(),len(A),flush=True)
    V=sum(A.values(),zero(9,L.dim))
    low=min(i for i,row in enumerate(V.tolist())if any(row))
    print('last',L.n,L.s,L.r0,L.r1,low,[str(pp(f))for f in L.keys],flush=True)
    return L,Z,C,V,8-low

def finish(L,Z,C,V,K):
    from v20jetind_exact import periods,encode,decode,sparse,apply,axpy,advance,O
    from sympy import S
    assert K<=6 and L.s==3
    assert L.flags==[[(0,-1),(1,1)]]
    def mat(x):
        return [[(i,q)for i,q in enumerate(row)if q]for row in x.tolist()]
    B=[[O]*L.n for _ in range(K+1)]
    for i,row in enumerate(C.tolist()):
        for j,q in enumerate(row):
            if q and Z.w[j]<=K:B[Z.w[j]][i]+=encode(Z.basis[j])*q
    G=periods(K)
    @lru_cache(None)
    def W(w):return encode(G(tuple((0,1,-1)[i]for i in w)))
    M=list(map(mat,L.M));Y=[mat(-L.right),*M[1:]]
    # advance() uses a module-global truncation order. Use this local closure.
    def march(start,M,rev=False):
        p=[list(t)for t in start]
        R=[[[O]*L.n for _ in range(K+1)]for _ in M]
        for i in range(K+1):
            if rev:
                for k,T in enumerate(M):axpy(p[i],apply(T,R[k][i]),-1)
            def walk(w,a):
                if not any(a):return
                h=i+len(w)+1
                for j,T in enumerate(M):
                    z=W((j,)+w)
                    if z:axpy(R[j][h],a,z)
                    if h<K:walk((j,)+w,apply(T,a))
            if i<K:walk((),p[i])
            if not rev:
                for k,T in enumerate(M):axpy(p[i],apply(T,R[k][i]))
        return p,R
    H,X=march(B,M)
    assert not any(any(apply(M[1],h))for h in H)
    U,Yr=march(H,Y,True)
    data=[]
    for i in range(K+1):
        t0=apply(mat(L.D0),B[i]);t1=apply(mat(L.D1),U[i])
        row=[]
        for j in range(3):
            v=list(X[j][i])
            axpy(v,Yr[0][i])
            if j:axpy(v,Yr[j][i],-1)
            else:axpy(v,t0)
            axpy(v,t1,-1)
            row+=v
        if L.r1:row+=apply(mat(L.P1),U[i])
        data.append(row)
    w=[O]*9
    for k,row in enumerate(V.tolist()):
        for j,q in enumerate(row):
            if q:
                for i in range(9-k):w[i+k]+=q*data[i][j]
    return normalise([decode(x)for x in w],6)

def run(J):
    ctx.cap=14
    L,Z,C,V,K=setup(J)
    W=finish(L,Z,C,V,K)
    print(J,W,flush=True)
    dump('signed_'+str(len(J)),dict(I=(11,15),edges=(2,3),J=J,color='FFF',b={str(i):str(x)for i,x in W.items()if x}))
if __name__=='__main__':
    for J in [(),(7,)]:run(J)
