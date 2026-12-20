"""Harmonic Feynman coordinates for a single extra 03 or 23 pole."""
from v20endFAcore import *

def alphabet(case):
    swap,case=divmod(case,2)
    x,y,a,b,t,s=ring().gens()[:6]
    A=1+a
    B=1+b
    h=1+t
    P=1+x
    U=1+a*h
    Z=t+b*h
    K=Z+B*y*t
    L=x+A*(1+P*y)
    M=(1+P*y)if case else x+A*P*y
    N=(x+A*P*y if case else 1+P*y)if swap else x+A
    return (x,P,y,a,A,b,B,t,h,s,U,Z,K,K+s*Z,1+B*y+s,1+s,N,L,M)
def connections(case,Z,external):
    F=alphabet(case)
    swap,case=divmod(case,2)
    L,R={},{}
    for i,d in ((0,3),(1,-5),(2,3),(3,0),(4,0),(7,0),(8,1),(10,-2),(16,0),(17,0),(18,0)):
        add(L,F[i],eye(2)*d)
    for i,d in ((2,0),(5,0),(6,3),(7,0),(8,0),(9,1),(11,0),(12,-2),(13,1),(14,-8)):
        add(R,F[i],eye(1)*d)
    if external:add(R,F[15],zero(1))
    def entry(j,k,T):
        M=zero(2)
        M[j,k]=1
        for i,d in T.items():add(L,F[i],M*d)
    entry(0,0,{0:-2 if case else 1,1:1,2:1,17:2,18:-3})
    if swap:
        entry(1,0,{0:1,16:-1,18:-1})
        entry(1,1,{0:-3*case,1:-1,2:-1,16:3})
    else:
        entry(1,0,{0:1,1:1,2:1,16:-1,18:-1} if case else {1:1,2:1,4:2,16:-1,18:-1})
        entry(1,1,{0:-3,16:3} if case else {0:-1,4:-2,16:3})
    def row(A):
        c=[Q(0)]*Z.r
        for v in A[:Z.N+1]:
            for t in sy.Add.make_args(sy.expand(v)):
                if t:
                    p,u=t.as_coeff_Mul()
                    c[Z.basis.index(u)]+=Q(str(p))
        return Mat([c])
    C=join(Z.base,Z.base if case or swap else row(gamma_ratio((1,2),(3,),Z.N)))
    return [(L,C),(R,Z.base)]

def sides(case,Z,external=True,verbose=False):
    out=[]
    for (D,C),path in zip(connections(case,Z,external),((2,0,4,1)if case==1 else (0,2,4,1),(5,3,4,1))):
        tab=[]
        for j in range(2):
            L=Stage(D,path[j:])
            if verbose:print(case,j,L.n,L.s,L.r0,L.r1,L.flags,flush=True)
            D,C=L.advance(C,Z)
            tab.append(L)
        if verbose:print('rank',C.nrows(),[(str(pp(k)),m.rank())for k,m in D.items()],flush=True)
        out.append((tab,D,C))
    return out
if __name__=='__main__':
    Z=MZV(5)
    for case in (0,1):sides(case,Z,True,True)
