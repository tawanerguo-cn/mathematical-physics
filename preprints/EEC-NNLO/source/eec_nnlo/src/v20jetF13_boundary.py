"""Only observables insensitive to the common B=infinity constant are retained."""
from v20jetF13_red import systems,s,lru_cache,planes
from v20jetF_boundary import seed,beta,mul,horizontal,N

@lru_cache(None)
def pseudo(A):
    A=s.Matrix(A)
    P=A
    while P.rank()!=(P*A).rank():
        P=P*A
    val=P.nullspace()
    if not val:return A.inv(),s.zeros(A.rows)
    U=s.Matrix.hstack(*val)
    D=s.Matrix.hstack(*P.T.nullspace()).T
    project=U*(D*U).inv()*D
    return (s.eye(A.rows)-project)*(A+project).inv(),project

def line(M,L,C,rho=1):
    H=-M-L
    I=horizontal(M,H,C,rho)
    V,pi=pseudo(s.ImmutableMatrix(H))
    J=[(V*M*v).applyfunc(s.expand) for v in I]
    return [i+j for i,j in zip(I,J)],J

def soft(shift,seven=False):
    M=s.Matrix([[1,0],[1,0]])
    H=s.diag(-3,0)
    C=[s.ones(2,1)]+[s.zeros(2,1)]*N
    z=shift if seven else 0
    return line(M-z*s.eye(2),H-(2-shift)*s.eye(2),C,1-z)

def hard(shift,seven=False):
    A,B=planes()
    X=(A[0]+A[2],A[1],A[3])
    P=s.diag(*([B[0]]*3))
    R=s.diag(*([B[1]+B[2]+shift*s.eye(4)]*3))
    for M,i,j in ((P,1,2),(R,0,2)):
        for a,c in ((i,j),(j,i)):
            M[4*a:4*a+4,4*a:4*a+4]+=X[c]
            M[4*a:4*a+4,4*c:4*c+4]-=X[c]
    U,V=seed(False)
    C=[]
    for u,v in zip(U,V):
        w=s.Matrix([u[0],u[0],u[1],u[1]]+[v[0],v[0],v[1],v[1]]*2)
        assert (P*w-w).applyfunc(s.expand).is_zero_matrix
        C.append(w)
    z=shift if seven else 0
    return line(P-z*s.eye(12),R,C,1-z)

@lru_cache(None)
def quotient(seven=False):
    A,B,L=systems(seven)
    M=sum(B,s.zeros(32))
    if seven:
        assert M.det()!=0
        return s.zeros(128,0),s.eye(128)
    U=s.Matrix.hstack(*M.nullspace())
    W=s.Matrix.vstack(U,U,U,U)
    assert all((M*(X*W)[:32,:]).is_zero_matrix for X in L)
    assert all(X*W==s.Matrix.vstack(*([(X*W)[:32,:]]*4)) for X in L)
    return W,(s.eye(128)-W*(W.T*W).inv()*W.T)

def boundary(seven=False):
    Z=beta(1,1)
    G=beta(2,6)
    # b*B(2b,6b)
    L=systems(seven)[-1][1]
    out={rho:[s.zeros(128,1) for _ in range(N+1)]for rho in (3,4,5,6)}
    for shift in (0,2):
        U,V=soft(shift,seven)
        W,H=hard(shift,seven)
        for i in range(4):
            for j in range(4):
                a=[0,1,0,2][i]
                for k in range(4):
                    off=32*j+8*i+k
                    hardB=H if j else W
                    softB=V if j else U
                    A=mul([r[4*a+k]for r in hardB],*([G]if shift else []))
                    D=mul(Z,[t[k%2] for t in softB],*([G]if shift else []))
                    for n in range(N+1):
                        if not shift:out[6][n][off]=A[n]
                        out[6-shift][n][off+4]=A[n]*(1 if shift else s.Rational(-1,2))
                        if i in (0,2):
                            val=D[n]/(1 if i==0 else 2)
                            if not shift:out[5][n][off]=val
                            out[5-shift][n][off+4]=val*(1 if shift else s.Rational(-1,2))
    Q=quotient(seven)[1]
    for rho,rows in out.items():
        for i,v in enumerate(rows):
            diff=(Q*(L*v-rho*v)).applyfunc(s.expand)
            assert diff.is_zero_matrix,(rho,i,[(k,z)for k,z in enumerate(diff) if z][:3])
    return out
if __name__=='__main__':
    print(list(boundary()))
