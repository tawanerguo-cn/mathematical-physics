"""u^delta regulator at the single resonant (pinch 0, detector 01) corner."""
from v20rvjet_pinitial import *
from v20jpent_rw import coeff_dC
from v20rvjet_period import transform
@lru_cache(None)
def contact():
    R0=s.zeros(32,1)
    for k,x in ((10,-3),(14,3),(16,-1)):R0[k]=s.Rational(x,2)
    return R0
def fp_moments(A,B,initial):
    iA,P=inverse(A);iB,Q0=inverse(B)
    assert all((A*P*v).applyfunc(s.expand).is_zero_matrix for v in initial)
    K=[]
    phi,L,R0=transform(A,B)
    for j in range(7):
        x=sum((phi[k]*initial[j-k]for k in range(j+1)),s.zeros(A.rows,1)).applyfunc(s.expand)
        y=sum((L[k]*initial[j-k]for k in range(j+1)),iA*initial[j]).applyfunc(s.expand)
        z=sum((R0[k]*initial[j-k]for k in range(j+1)),-iB*x).applyfunc(s.expand)
        r=(P*initial[j]).applyfunc(s.expand)
        assert (Q0*x).applyfunc(s.expand).is_zero_matrix
        assert (A*y+B*z+r).applyfunc(s.expand).is_zero_matrix
        K.append(tuple(map(s.Matrix,(y,z,r))))
    return K
def contact_matrices():
    U,H,P,Q1=proj(0,1)
    d=32
    R0=contact()
    assert (U[0]*R0).is_zero_matrix
    X=P*s.Matrix.vstack(R0,s.zeros(3*d,1))
    V=[]
    for n,T in enumerate(H):
        Z=s.zeros(4*d,1)
        Z[2*d:3*d,:]=int(n==0)*R0
        Z[3*d:,:]=(-int(n==0)+int(n==2))*R0
        k=(2,6,0)[n]
        assert (T*X-k*X).is_zero_matrix
        V.append(s.SparseMatrix(T.row_join(P*Z).col_join(s.Matrix([[0]*T.rows+[k]]))))
    return U,V,P,Q1
def fp_init():
    U,H,P,Q1=contact_matrices()
    K=fp_moments(U[0]+U[3],U[1],first_bnd(0,1))
    g=reg(gamma(((1,1),(1,-1)))[1])
    d0,f0,h0=[p[0]for p in coll(1,-3)]
    d1,f1,h1=[coeff_dC(1,n,-3,m)for n,m in [(0,0),(1,-1),(0,-1)]]
    D0=[d0,[-v for v in d0],[x-y for x,y in zip(h0,f0)]]
    D1=[d1,[-v for v in d1],[x-y for x,y in zip(h1,f1)]]
    V=[]
    for k,(a,b0,r) in enumerate(K):
        # s=(1,3,...) shifted by eta in the collision. sinfac(eta)=1/eta+O(eta).
        for ix,v in enumerate((20,24,26)):
            a[v]+=conv(g,D1[ix])[k]
            a[v+1]+=conv(sinfac(-1),D0[ix])[k]
            r[v]+=conv(g,D0[ix])[k]
        r=r.applyfunc(s.expand)
        u0=-2*r[16]
        assert (r-contact()*u0).applyfunc(s.expand).is_zero_matrix,(k,r)
        c=s.Matrix(P[96:,96:]*a)
        u=(U[0]*a+U[1]*b0+r).applyfunc(s.expand)
        c[:2,:]=u[26:28,:]/4
        V0=s.Matrix.vstack(a,b0,s.zeros(32,1),c)
        delta=(U[0]*a+U[1]*b0+U[3]*(Q1[96:,96:]*c)+r).applyfunc(s.expand)
        assert delta.is_zero_matrix,(k,delta)
        V.append(V0.col_join(s.Matrix([u0])).applyfunc(s.expand))
    return H,V
if __name__=='__main__':print(fp_init()[1][0])

