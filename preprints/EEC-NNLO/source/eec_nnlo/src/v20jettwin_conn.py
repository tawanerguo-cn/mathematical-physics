"""K3q;4 spectator-pair coordinates. Canonical linear systems."""
import sympy as s
from functools import lru_cache
from v20jetsquare_reduce import gauss_matrices
from itertools import combinations
# x poles: 0,-1,-r/q,-r,-1/q. r poles: 0,1,q,1/q.
# Remaining powers use (r,r-1,r-q,r-1/q,q,q-1,q+1).
DX={(0,1):( 1,(0,0,0,0,0,0,0)),(0,2):( 1,(1,0,0,0,-1,0,0)),
    (0,3):( 1,(1,0,0,0,0,0,0)),(0,4):( 1,(0,0,0,0,-1,0,0)),
    (1,2):( 1,(0,0,1,0,-1,0,0)),(1,3):( 1,(0,1,0,0,0,0,0)),
    (1,4):(-1,(0,0,0,0,-1,1,0)),(2,3):( 1,(1,0,0,0,-1,1,0)),
    (2,4):(-1,(0,1,0,0,-1,0,0)),(3,4):(-1,(0,0,0,1,0,0,0))}
DR={(0,1):(-1,(0,0,0)),(0,2):(-1,(1,0,0)),(0,3):(-1,(-1,0,0)),
    (1,2):(-1,(0,1,0)),(1,3):( 1,(-1,1,0)),(2,3):(1,(-1,1,1))}
DQ={(0,1):(-1,()),(0,2):(1,()),(1,2):(2,())}

def push(M,R,D):
    n=len(M);d=M[0].rows
    B=[s.diag(*([m]*n))for m in R]
    for (i,j),(_,a) in D.items():
        for k,v in enumerate(a):
            if not v:continue
            for l,m in ((i,j),(j,i)):
                B[k][d*l:d*l+d,d*l:d*l+d]+=M[m]*v
                B[k][d*l:d*l+d,d*m:d*m+d]-=M[m]*v
    return B

def pair():
    return s.Matrix([[0,0,0],[1,-1,0],[0,0,1]]),s.Matrix([[0,0,0],[0,1,0],[1,0,-1]])
def angular():
    M,N=pair();I=s.eye(3)
    X=(3*I+N,-3*I+M,-3*I+M,-M-N,-M-N)
    # 1-z=x(1-q)(1-r)/[q(x+r)(x+1/q)].
    S=(2*I,I+N,I*0,I*0,-I-N,-2*I+N,I*0)
    return X,S
def project():
    # At the interior and reciprocal moving poles keep x-period differences.
    d=3;T=s.zeros(36,60);T[:30,:30]=s.eye(30)
    for k,(i,j)in enumerate(((1,2),(3,4))):
        T[30+d*k:33+d*k,30+15*k+i*d:30+15*k+i*d+d]=s.eye(d)
        T[30+d*k:33+d*k,30+15*k+j*d:30+15*k+j*d+d]=-s.eye(d)
    return T

@lru_cache(None)
def systems():
    X,S=angular()
    B=push(X,S,DX);R=B[:4]
    Q=push(R,B[4:],DR)
    T=project();U=T.T*(T*T.T).inv()
    Q=[T*q*U for q in Q]
    C=push(R,B[4:],DR)
    for a,b in zip(Q,C):assert a*T==T*b
    G=gauss_matrices(7)+ (s.zeros(2),)
    V=[s.kronecker_product(s.eye(2),q)+s.kronecker_product(g,s.eye(q.rows))for q,g in zip(Q,G)]
    return X,R,Q,V
if __name__=='__main__':
    for m in systems():
        print('size',m[0].rows)
        print([u.eigenvals()for u in m])
        print('sum',sum(m,s.zeros(m[0].rows)).eigenvals())
        print('denoms',set.union(*(set(s.denom(t)for t in u)for u in m)))
