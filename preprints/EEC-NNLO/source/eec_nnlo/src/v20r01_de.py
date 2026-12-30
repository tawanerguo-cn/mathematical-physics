"""Canonical logarithmic systems of the energy fraction f and the sum P."""
import sympy as s
from functools import lru_cache
from v20rvjet_rat import R,b,Q,P,Mat,mat

def systems():
    # columns 1,A,J_U,J_V,J_W.
    I=s.eye(5)
    A=3*I;B=3*I;C=s.zeros(5);D=s.zeros(5)
    A[2,2]+=1;B[2,2]-=1;B[2,0]+=1
    A[3,3]-=1;A[3,0]+=1;B[3,3]+=1
    A[4,4]-=1;A[4,1]+=1;B[4,4]-=1;B[4,0]+=1;B[4,1]-=1
    C[4,4]=2
    f=(A,B,C,D)
    H=6*I;L=s.eye(5)
    H[1,0]+=1;H[1,1]-=2
    L[1,0]-=1;L[1,1]+=1
    # dlog X = dlog P + dlog(f-1/P).
    H[4,0]+=1
    L[4,0]-=1;L[4,1]+=1
    Y=[s.diag(*([U]*4))for U in (H,L,s.zeros(5))]
    sep={(0,1):(0,0,0),(0,2):(-1,0,0),(1,2):(-1,1,0),
         (0,3):(-1,1,0),(1,3):(-1,0,0),(2,3):(-1,0,1)}
    for i in range(4):
        for j in range(4):
            if i==j:continue
            ii=slice(5*i,5*i+5);jj=slice(5*j,5*j+5)
            for k,w in enumerate(sep[min(i,j),max(i,j)]):
                Y[k][ii,ii]+=w*f[j]
                Y[k][ii,jj]-=w*f[j]
    return tuple(map(s.ImmutableMatrix,f)),tuple(map(s.ImmutableMatrix,Y))
F,PDE=systems()

def sparse(M):
    return tuple(tuple((int(j),int(c))for (i,j),c in M.todok().items()if i==r)for r in range(M.rows))
@lru_cache(None)
def inv(index,a):
    # (a I + b M)^-1. index 0,1 label the polynomial parts at infinity,
    # otherwise use 10+j and 20+j for a pole of f or P.
    M=(sum(F,s.zeros(5))if index==0 else sum(PDE,s.zeros(20))if index==1
       else F[index-10]if index<20 else PDE[index-20])
    n=M.rows
    assert a
    # Rational interpolation is unnecessary. Evaluate by Cayley--Hamilton.
    L=mat(M);I=mat(s.eye(n))
    vectors=[I]
    den=[Q(1)]
    for j in range(1,n+1):
        V=L*vectors[-1]
        d=sum(V[i,i]for i in range(n))/(j*a)
        den.append(d)
        if j<n:vectors.append(I*d-V*Q(1,a))
    return tuple(tuple((j,R(P([V[i,j]for V in vectors]),P(den)*a))for j in range(n)
                       if any(V[i,j]for V in vectors))for i in range(n))
if __name__=='__main__':
    for M in (*F,*PDE):print(M.eigenvals())
    print('inf',sum(PDE,s.zeros(20)).eigenvals())
