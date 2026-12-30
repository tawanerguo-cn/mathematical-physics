"""One external cluster fraction, group 106. The extra two beam
integrals at the moving pole close with the two Gauss moments."""
import sympy as s
from functools import lru_cache
from v20jettwin_conn import angular,push,DX,DR,gauss_matrices

def beam():
    L=[s.zeros(4)for _ in range(12)]
    A,B=gauss_matrices(7)
    L[9][:2,:2]=A;L[10][:2,:2]=B-3*s.eye(2)
    M=s.Matrix([[0,1],[0,-1]]);N=s.Matrix([[0,0],[-12,8]])
    R0=4*s.eye(2)+M;R1=4*s.eye(2)-M-N
    H=s.Matrix([[-1,0],[-3,0]]);K=-s.eye(2)-H
    L[9][2:,2:]=M;L[10][2:,2:]=-M-N
    for U,V,l in ((R0,s.eye(2),2),(R1,H,0),(N,K,3)):
        for i,d in ((l,1),(9,1),(5,-1)):
            L[i][2:,:2]-=d*V
            L[i][2:,2:]+=d*U
    return L

def project(d):
    T=s.zeros(12*d,20*d);T[:10*d,:10*d]=s.eye(10*d)
    for k,(i,j)in enumerate(((1,2),(3,4))):
        for l,v in [(i,1),(j,-1)]:
            a=(10+k)*d;b=(10+5*k+l)*d
            T[a:a+d,b:b+d]=v*s.eye(d)
    return T

@lru_cache(None)
def systems():
    X,S=angular()
    S=list(S);S[5]+=3*s.eye(3)
    Z=[s.kronecker_product(s.eye(4),m)+s.kronecker_product(l,s.eye(3))for m,l in zip((*X,*S),beam())]
    A=Z[:5]
    B=push(A,Z[5:],DX);R=B[:4]
    C=push(R,B[4:],DR)
    T=project(12);U=T.T*(T*T.T).inv()
    Q=[T*q*U for q in C]
    for a,b in zip(Q,C):assert a*T==T*b
    return A,R,Q

def order(n=4):
    return [j*3*n+3*i+k for i in range(n)for j in range(12)for k in range(3)]

if __name__=='__main__':
    for m in systems():
        print(m[0].rows,[q.eigenvals()for q in m])
        print('sum',sum(m,s.zeros(m[0].rows)).eigenvals())
    M=systems()[-1];P=order()
    for m in M:
        q=m.extract(P,P)
        print('diag',q[72:,72:].eigenvals(),q[:72,72:].is_zero_matrix)
