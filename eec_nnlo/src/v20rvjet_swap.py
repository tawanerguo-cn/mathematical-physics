"""Exchange X,Y of cut 1 detector 01 by exact partial fractions on canonical moments."""
from v20rvjet_d2 import *
from v20jpent_seed import axis,initial,boundary
def swap():
    A,B,H0=chain2()
    J=Push(det2(),'X',[(X+1,None)])
    K=Push(J.next,'Y')
    dim=K.d
    W=Mat(B.d,K.d)
    for q,F in enumerate(B.B):
        if not F:continue
        U,V=B.coef[q][:2]
        kept=defaultdict(lambda:Mat(F.nrows(),J.n))
        D=defaultdict(lambda:Mat(F.nrows(),J.d))
        ZZ=[]
        for i,R in enumerate(A.B):
            if not R:
                ZZ.append(Mat(F.nrows(),J.n))
                continue
            m=A.offset[i];n=R.nrows()
            ZZ.append(Mat([row[m:m+n]for row in F.tolist()])*R)
        if B.ids[q]not in J.ids:
            Z0=-sum(ZZ,Mat(F.nrows(),J.n))*sum(A.M,Mat(J.n,J.n)).inv()
            ZZ=[Z+Z0*M for Z,M in zip(ZZ,A.M)]
        for i,Z in enumerate(ZZ):
            if not Z:continue
            t=A.poles[i];cx=t.derivative(J.var)
            v=U*(t-X*cx)-V*cx
            rt=[p for p,k in factor(v)[1]if degrees[p][K.var]]
            assert len(rt)==1 and rt[0]in K.ids,(v,t,B.poles[q])
            r=K.ids.index(rt[0])
            kept[r]+=Z
            if not cx:continue
            j=J.ids.index(ident(t))
            assert not Z*(eye(J.n)-J.J[j]*J.B[j])
            D[r]-=Z*J.Y[j]
        for r,Z in kept.items():
            if not Z:continue
            assert B.ids[q]in J.ids,(B.poles[q],K.poles[r],Z.rank())
            j=J.ids.index(B.ids[q])
            D[r]+=Z*J.Y[j]
        V=Mat(F.nrows(),K.d)
        for r,Z in D.items():
            if K.pivot!=r:assert not Z*(eye(K.n)-K.J[r]*K.B[r]),(B.poles[q],K.poles[r])
            V+=Z*K.Y[r]
        for i,row in enumerate(V.tolist()):
            for j,x0 in enumerate(row): W[B.offset[q]+i,j]=x0
    assert W.rank()==dim
    for key,M in B.next.items():assert W*K.next[key]==M*W
    print('rank, flat',dim,flush=True)
    return (A,B),(J,K),W
def check(n=2):
    G,T,W=swap()
    S=initial(n)
    for p in T:S=axis(p,S,'ahYX')
    R=boundary(2,G,n)
    for j,(x,y)in enumerate(zip(R,S)):
        V=(x-sym(W)*y).applyfunc(s.expand)
        assert V.is_zero_matrix,(j,[(i,x0)for i,x0 in enumerate(V)if x0][:8])
    print('matched through order',n)
if __name__=='__main__':check(7)

