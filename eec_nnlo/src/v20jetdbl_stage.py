"""Exact ray connections after one massless angular pole has been integrated."""
from v20stage import *
from v20jetdbl import projected,read
from v20rayform import Reduction
from v20jetdbl_seven import Seven
import sympy as sy
def gamma_ratio(A,B,N=7):
    f=[0,0]+[(-1)**k*sy.zeta(k)*(sum(a**k for a in A)-sum(b**k for b in B))for k in range(2,N+1)]
    out=[sy.S.One]
    for i in range(1,N+1):out.append(sy.expand(sum(out[i-k]*f[k]for k in range(2,i+1))/sy.Integer(i)))
    return out
def factors():
    R,Q0,W,S=ring().gens()[:4]
    return (R,S,1+R,1+S,W,1+W,(1+S)*(1+W)+R*(1+S+W),
          (1+S)*(1+W)+S*W*Q0,Q0,1+Q0,1+R+S,1+S+S*Q0)

def start(Z):
    F=factors()
    I=eye(3)
    M=Mat([[0,0,0],[1,-1,3],[0,0,4]])
    B=Mat([[0,0,0],[-1,-3,-3],[-1,-3,-3]])
    D={}
    for t,d in zip(F,(1,2,0,-2,0,-2,1,1,1,0,-8,0)):add(D,t,I*d)
    add(D,F[8],M);add(D,F[9],B)
    def row(A):
        c=[Q(0)]*Z.r
        for v in A[:Z.N+1]:
            for term in sy.Add.make_args(sy.expand(v)):
                if term:
                    p,u=term.as_coeff_Mul()
                    c[Z.basis.index(u)]+=Q(str(p))
        return Mat([c])
    F0=row(gamma_ratio((4,4),(8,)))*Q(1,2)
    H=row(gamma_ratio((1,1,-4,4),(-3,5)))*Q(5,4)
    C=join(F0,F0+H*Q(3,5),H)
    return D,C
def layers(Z,order=(0,1,2,3)):
    D,C=start(Z)
    tab=[]
    for k,j in enumerate(order):
        L=Stage(D,order[k:])
        print('step',k,L.n,L.s,L.r0,L.r1,L.flags,flush=True)
        D,C=L.advance(C,Z)
        print('rank',C.nrows(),flush=True)
        tab.append(L)
    return tab
if __name__=='__main__':
    Z=MZV(6)
    Y=layers(Z)
    T,cnt=projected(read())
    print(len(T))
    print([(min(x),max(x))for x in zip(*(e for K,e,i in T))])
