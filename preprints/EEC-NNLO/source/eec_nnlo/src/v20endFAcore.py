"""I=(7,13,15^k), no pole on leg 3. Canonical 4-state angular system."""
from v20stage import *
from v20jetdbl_stage import gamma_ratio
import sympy as sy

def factors():
    x,C,U,V,S=ring().gens()[:5]
    return (x,1+x,C,1+C,x+(1+x)*C,1+(1+x)*C,U,1+U,V,1+V,
            U+V+U*V,1+C+V,S,1+S,1+(1+U)*C,1+S+(1+U)*C,(1+S)*(1+V)+C)

def start(Z):
    F=factors()
    I=eye(4)
    D={}
    for f,d in zip(F,(2,-4,3,0,0,0,-1,2,0,0,1,-2,1,0,0,-8,1)):add(D,f,I*d)
    def addrow(row,col,terms):
        M=zero(4)
        M[row,col]=1
        for i,u in terms.items():add(D,F[i],M*u)
    # a=(t+C)*Y/C, V=tY(1+C)/C, v=Y, u=tY/C, c=t(Y+C)/C.
    # coefficients on x,1+x,C,1+C,t+C numerator,Y+C numerator.
    addrow(0,0,{0:2,1:2,2:1,3:2,4:-3})
    addrow(1,0,{2:1,4:-1})
    addrow(1,1,{1:2})
    addrow(2,0,{0:1,4:-1,5:-1})
    addrow(2,2,{0:1,1:-2,2:-1,5:3})
    addrow(3,3,{0:1,1:-1})
    for j,k in ((0,-1),(2,3)):addrow(3,j,{1:-k,2:-k,5:k})
    for j,k in ((0,-1),(1,3)):addrow(3,j,{0:-k,1:k})
    def row(A):
        c=[Q(0)]*Z.r
        for v in A[:Z.N+1]:
            for t in sy.Add.make_args(sy.expand(v)):
                if t:
                    p,u=t.as_coeff_Mul()
                    c[Z.basis.index(u)]+=Q(str(p))
        return Mat([c])
    A=row(gamma_ratio((1,2),(3,),Z.N))
    C=join(Z.base,A,Z.base,A*3+Z.base)
    return D,C

def stages0(Z,order=(0,4,2,3,1)):
    D,C=start(Z)
    tab=[]
    for i,j in enumerate(order):
        L=Stage(D,order[i:])
        print(j,L.n,L.s,L.r0,L.r1,L.flags,flush=True)
        if j==1:
            print([(str(pp(k)),m.rank()) for k,m in D.items()],flush=True)
        D,C=L.advance(C,Z)
        print('rank',C.nrows(),flush=True)
        tab.append(L)
    return tab
if __name__=='__main__':stages0(MZV(5))
