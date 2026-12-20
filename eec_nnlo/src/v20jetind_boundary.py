"""t=0 Frobenius data. All vectors are multiplied by b^2."""
import sympy as s
from itertools import product
from functools import lru_cache
from v20jetpair_exact import mzv, gamma_ratio, mul
from v20jetind_reduce import systems
N=6
def beta(p,q):
    return [u*s.Rational(p+q,p*q)for u in gamma_ratio((p,q),(p+q,))]
def horizontal(M,H,C,rho):
    # b * integral Y(v) dv/v, with Y(v) ~ v^(rho*b)*C.
    G=mzv()
    R=[v/rho for v in C]
    for j in range(1,N+1):
        A=s.zeros(M.rows)
        for w in product((0,1),repeat=j-1):
            g=G((0,)+w)
            if not g:continue
            V=s.eye(M.rows)
            for i in w:V=V*(M,H)[i]
            A+=g*V
        for k in range(N-j+1):R[k+j]+=A*C[k]
    return [v.applyfunc(s.expand)for v in R]

@lru_cache(None)
def hard(c):
    # dlog in v after u integral; components du/u and du/(1-u).
    M=s.Matrix([[-1,6],[1,-6]])+c*s.eye(2)
    H=s.Matrix([[0,0],[-1,-2]])+6*s.eye(2)
    C=[s.Matrix([6,1])*u/7 for u in beta(1,6)]
    I=horizontal(M,H,C,c)
    J=[(H.inv()*M*v).applyfunc(s.expand)for v in I]
    def arrange(U):
        a,b=U
        return s.Matrix([a+b,b,b,(a+2*b)/8])
    return [(arrange(i+j),arrange(j))for i,j in zip(I,J)]

def soft():
    M=s.Matrix([[1,0],[1,0]])
    H=s.Matrix([[-1,0],[-1,-2]])
    S=horizontal(M,H,[s.ones(2,1)]+[s.zeros(2,1)]*N,1)
    A=[v[1] for v in S]
    V=beta(1,6)
    U=[-v for v in gamma_ratio((1,-1),())]
    return [s.Matrix([1,s.Rational(1,7),s.Rational(1,7),s.Rational(1,7)])*f for f in mul(U,V)], \
        [s.Matrix([1,s.Rational(1,7),s.Rational(1,7),s.Rational(1,7)])*f for f in mul(A,V)]

def boundary(opp):
    A=systems(opp)[2][0];data={}
    hard1=hard(1);hard2=hard(2)
    U,V=soft()
    B=beta(1,1)
    d=A.rows
    for rho in ([3,4,5] if opp else [4,5]):
        rows=[]
        for n in range(N+1):
            C=s.zeros(d,1)
            for j in range(d//16):
                for i in range(4):
                    off=16*j+4*i; k=int(j in (1,3))
                    if rho==3:
                        v=sum(B[l]*hard2[n-l][k][i]for l in range(n+1))
                        vec=[0,v,0,v]
                    elif rho==4:
                        v=hard1[n][k][i]
                        vec=[v,-v if opp else v]*2
                    elif j==2:vec=[U[n][i],0 if opp else U[n][i]]*2
                    elif j==0 and opp:vec=[0,V[n][i]]*2
                    else:continue
                    C[off:off+4,0]=s.Matrix(vec)
            C=C.applyfunc(s.expand)
            bad=(A*C-rho*C).applyfunc(s.expand)
            assert bad.is_zero_matrix,(opp,n,rho,[(j,v)for j,v in enumerate(bad)if v][:5])
            rows.append(C)
        data[rho]=rows
    return data
if __name__=='__main__':
    for t in [True,False]:
        for k,V in boundary(t).items():print(t,k,V[0].T,flush=True)
