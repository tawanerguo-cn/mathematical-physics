"""Dense and sparse t pushes must induce the same y connection."""
from v20endFAminimal import *
from v20endFAword import boundary,mzv_product
from v20stage import projector,join
def dense(a):
    M=Mat(len(a),len(a))
    for i,row in enumerate(a):
        for j,v in row:M[i,j]+=v
    return M
def check():
    S,keys=construct()
    L=Vertical(0,False,S,keys)
    X=Horizontal(L)
    Z=MZV(5)
    R=Stage({k:dense(v) for k,v in L.D.items()},(4,1))
    W=join(*R.blocks[:R.s],R.H0,R.H1)
    print('dims',L.s,X.n,R.dim,flush=True)
    U,V=boundary(L,5)
    M=[Mat([r[:Z.r]for r in C.tolist()])for t,d,C in S]
    C=mzv_product(*M,Z)
    V0=R.boundary(C,Z)
    print('boundary',V==W*V0,flush=True)
    D=R.connection()
    for j,m in zip(X.ids,X.M):
        A=dense(m)
        B=D[L.ykeys[j]]
        Diff=A*W-W*B
        print(j,not Diff,flush=True)
        if Diff:
            print(Counter((i//L.n,k//L.n)for i,r in enumerate(Diff.tolist())for k,v in enumerate(r)if v),flush=True)
    return X,R,W
if __name__=='__main__':check()
