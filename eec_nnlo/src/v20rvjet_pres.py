"""The collision at u = -t/(1-2t) only occurs in differences of end-point moments."""
from v20rvjet_piweight import *
from v20rvjet_period import transform,inverse

@lru_cache(None)
def proj(i,j):
    M,X,U,T=psys(i,j)
    h,l,n=dimensions(i,j);d=U[0].rows
    k0=4 if j else 5
    cols=[a for a in range(len(sel(j)))if sel(j)[a]>=k0]
    rows=[c*h+k for c in cols for k in range(h)]
    hit=[(2*h*n+a)*l+k for a in rows for k in range(l)]
    Z=kron((X[4]-X[3])[rows,:],s.eye(l))
    V=s.eye(d)[:,hit]
    assert Z*V==s.eye(Z.rows)
    P=s.SparseMatrix(s.diag(s.eye(3*d),Z))
    Q1=s.SparseMatrix(s.diag(s.eye(3*d),V))
    H=[P*s.SparseMatrix(t)*Q1 for t in T]
    laws=kron(sum((m*x for m,x in zip(M,X)),s.zeros(n*h,X[0].cols)),s.eye(l))
    K=s.SparseMatrix(s.Matrix.hstack(*laws.nullspace()))
    for a,t in zip(H,T):
        miss=a*P-P*s.SparseMatrix(t)
        assert miss[:,:3*d].is_zero_matrix
        assert (miss[:,3*d:]*K).is_zero_matrix
    return U,H,P,Q1
def verify(i,j):
    U,H,P,Q1=proj(i,j)
    V=readstash(f'pc{i}',j)
    w,X,_,_=psys(i,j)
    h,l,n=dimensions(i,j)
    L=kron(sum((m*x for m,x in zip(w,X)),s.zeros(n*h,X[0].cols)),s.eye(l))
    K=mat(s.Matrix.hstack(*L.nullspace()))
    R=mat(Q1)*mat(P)
    b0=R.nrows()
    for k in range(8):
        x=Mat(3,b0)
        for (a,g),v in V.items():x[a//b0,a%b0]=v[k]
        D=x*R-x
        d=K.nrows()
        assert not any(Mat([r[n0*d:(n0+1)*d]for r in D.tolist()])*K for n0 in range(4)),(i,j,k)
    return H
if __name__=='__main__':
    for i in (0,2):
        for j in (0,1):print(i,j,verify(i,j)[0].rows,flush=True)

