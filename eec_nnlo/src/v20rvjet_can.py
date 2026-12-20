"""Constant connection matrices, epsilon form. The small parameter is b=-epsilon."""
import sympy as s
from functools import lru_cache
from itertools import product
def block(a,b,c,d):
    return a.row_join(b).col_join(c.row_join(d))
def kron(A,B):return s.kronecker_product(A,B)
def xp(keep=False):
    # Components g(0), g2(1), g1(1), b Y2_1, b (Y3_1-Y3_2).
    I=s.eye(2)
    J=s.Matrix([[1,-2],[0,0]])
    K=s.Matrix([[-2,2],[0,0]])
    g0=s.Matrix([[2,0,0,0,0],[1,0,0,0,0]])
    g1=s.Matrix([[0,0,1,0,0],[0,1,0,0,0]])
    L=s.Matrix([[0,0,0,1,0],[-1,1,0,0,0]])
    R=s.Matrix([[0,0,0,0,1],[0,0,0,0,0]])
    if keep:
        g0,g1,L=[a.row_join(s.zeros(2,1))for a in (g0,g1,L)]
        R=s.eye(6)[4:,:]
    C0=g1-g0-L-K*R
    # dlog in (t,1-t,u,1-u,1-tu)
    t=(1,0,0,0,0);v=(0,1,0,0,0);r=(1,0,0,1,-1);q=(0,1,0,0,-1);diff=(-1,1,1,-1,0)
    out=[]
    for i in range(5):
        H=I*t[i]+(J+K)*r[i]
        E=(I*v[i]+J*r[i]+K*q[i])*g1
        Z=H*L-(J*L-C0)*t[i]+K*(L-R)*diff[i]+g1*(v[i]-t[i])+g0*t[i]
        W=H*R-(J*R-C0)*r[i]+(R-L)*diff[i]+g1*(q[i]-r[i])+g0*r[i]
        assert Z[1,:]==E[1,:]
        out.append(s.zeros(1,R.cols).col_join(E[1,:]).col_join(E[0,:]).col_join(Z[0,:]).col_join(W if keep else W[0,:]-W[1,:]))
    return tuple(out)
def angle(slope):
    if slope is None:return s.zeros(1),s.zeros(1)
    if len(slope)==2:
        a,p=slope
        return s.Matrix([[0,1],[0,-1]]),s.Matrix([[0,0],[-a*p,1+a+p]])
    a,p,q=slope
    if a==3:
        z=s.Rational(q,a)
        return s.Matrix([[0,a,0],[0,-1,0],[-1-p,0,a+1+p]]),s.Matrix([[p,0,-p],[z*(-a+p),a+1+q,-p*z],[1+p,0,-1-p]])
    return s.Matrix([[0,a,0],[0,-1,0],[-(a+1),2*(a+1),a+1+p]]),s.Matrix([[a,-a,-a],[0,a+1,-q],[a+1,-2*(a+1),q-a-1]])
@lru_cache(None)
def system(kind,slopes,exp):
    if kind=='eik':T,V,U,W,X=xp()
    elif kind=='six':T,V,U,W,X=xp(True)
    elif kind=='lambda':T,V,U,W,X=s.zeros(2),s.diag(0,1),s.zeros(2),s.zeros(2),s.zeros(2)
    else:T,V,U,W,X=(s.zeros(1) for i in range(5))
    a,p,m,n,d=exp
    A,B=angle(slopes)
    g=s.eye(A.rows);I=s.eye(T.rows*g.rows)
    U0=I*m+kron(U,g)+kron(s.eye(T.rows),A)
    U1=I*n+kron(W,g)+kron(s.eye(T.rows),B)
    U2=kron(X,g)+I*d
    D=kron(T,g)+I*a;F=kron(V,g)+I*p
    AA=block(D,U2,0*I,D-U0-U1)
    BB=block(F,0*I,U0,F+U1+U2)
    return (U0,U1,U2),(AA,BB)
if __name__=='__main__':
    for k in ('eik','lambda','plain'):
        for j in (0,1):
            slopes=(3,-3)if j else None
            M,N=system(k,slopes,(2,5,1,1+3*j,-8))
            print(k,j,[sorted(X.eigenvals())for X in M+N])
    for a,p,q,j in [(3,-3,0,1),(0,3,3,0),(1,3,3,0),(3,-3,1,1),(3,-2,0,1)]:
        exp=(2+int(p==-2 or q==1 or a==1),6-int(p==-2 or q==1 or a==1),1,1+3*j,-8)
        M,N=system('plain',(a,q,p),exp)
        print(a,q,p,j,[sorted(X.eigenvals())for X in M+N])
    print(xp())
