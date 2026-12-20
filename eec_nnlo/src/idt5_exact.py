"""Single closed Clifford trace for the five-body identical-flavor interference.
Uses real generators of the opposite signature, i times a physical gamma matrix.
All entries are rational. Includes the three-gluon vertex.
"""
from idt5 import *
import math,time
from fractions import Fraction
try:
    from flint import fmpq_mat as Mat, fmpq as Q
except ImportError:
    from sympy import Matrix as Mat,Rational as Q
eta=[1,-1,-1,-1]
I=np.eye(2,dtype=int);J=np.array([[0,1],[-1,0]])
B=np.array([[0,1],[1,0]]);Z=np.diag([1,-1])
g=[Mat(np.kron(a,b).tolist()) for a,b in [(J,I),(B,I),(Z,B),(Z,Z)]]
ID=Mat(np.eye(4,dtype=int).tolist())
for i in range(4):
    for j in range(4):assert g[i]*g[j]+g[j]*g[i]==ID*(-2*eta[i]*int(i==j))
def slash(k):return sum((g[i]*(eta[i]*int(k[i])) for i in range(1,4)),g[0]*int(k[0]))
def dot(p,k):return int(sum(p[i]*k[i]*eta[i] for i in range(4)))
def prop(p):return slash(p)*Q(1,dot(p,p))
def reverse(M):return -g[0]*M.transpose()*g[0]
def tr(M):return sum(M[i,i] for i in range(4))
def open_lines(p,mu,nu):
    p1,p2,p3,p4,k=p
    K=p3+p4;L=K+k
    s=dot(K,K);t=dot(L,L)
    H=g[mu];V=g[nu] # photon and gluon indices contracted later
    Q1=prop(p1+L);Q2=prop(-p2-L)
    def J(U):return U*Q1*H+H*Q2*U
    def line(U,a,Y,b):
        l=prop(p1+a);r=prop(-p2-b)
        return U*l*Y*Q1*H+U*l*H*r*Y+H*Q2*U*r*Y
    # Four blocks of the tensor sum sum_alpha O_alpha tensor D_alpha.
    P=[];S=[];W=[]
    for a,U in enumerate(g):
        l=line(V,k,U,K);r=line(U,K,V,k)
        b=V*prop(p3+k)*U;d=U*prop(-p4-k)*V
        j=J(U)
        P.append(((l+r)*Q(eta[a],s),U))
        S.append((j,(b+d)*Q(eta[a],t)))
        W.append(((l-r)*Q(eta[a],2*s)-j*Q(eta[a]*int((-L-K)[nu]),s*t),U))
        W.append((j,(d-b)*Q(eta[a],2*t)))
    W.append((J(slash(K-k))*Q(-1,s*t),V))
    W.append((J(V)*Q(-1,s*t),slash(k+L)))
    return P,S,W
def raw(p):
    scale=dot(sum(p),sum(p))
    p1,p2,p3,p4=map(slash,p[:4])
    x=p[list(X)]
    G=[[Q(0) for j in range(3)] for i in range(3)]
    for mu in range(4):
        for nu in range(4):
            d=open_lines(p,mu,nu);h=open_lines(x,mu,nu)
            # Tr(1 A 2 rev(D) 3 B 4 rev(C)); reversal signs cancel.
            left=[[(p1*a*p2,p3*b*p4) for a,b in u] for u in d]
            right=[[(reverse(c),reverse(r)) for c,r in u] for u in h]
            for i,j in [(0,0),(0,1),(1,0),(1,1),(0,2),(1,2),(2,0),(2,1)]:
                val=sum(tr(a*r*b*c) for a,b in left[i] for c,r in right[j])
                G[i][j]+=val*eta[mu]*eta[nu]
    P,S,W=G
    scale=Q(scale**2,8)
    v=[P[0]+P[1]+S[0]+S[1],(S[0]+S[1])/2-S[2],(P[0]+P[1])/2+P[2],
       (P[1]+S[1])/2-W[1],(P[0]+S[0])/2+W[0]]
    return [Fraction(str(z*scale)) for z in v]
def exact_inv(p):
    return [Fraction(2*dot(a,b),dot(sum(p),sum(p))) for a,b in combinations(p,2)]
def integer_event(seed):
    rng=np.random.default_rng(seed)
    while True:
        a,b,c=rng.integers(-7,8,(3,5))
        p=np.stack([a*a+b*b+c*c,2*a*c,2*b*c,a*a+b*b-c*c],axis=1)
        if np.min(p[:,0])>0 and min(exact_inv(p))>0 and np.linalg.matrix_rank(p)==4:return p
if __name__=='__main__':
    p=integer_event(31)
    a=evaluate(exact_inv(p));start=time.time();b=raw(p)
    print('timing',time.time()-start)
    print([float(x) for x in a]);print([float(x) for x in b]);print([float(x-y) for x,y in zip(a,b)])
