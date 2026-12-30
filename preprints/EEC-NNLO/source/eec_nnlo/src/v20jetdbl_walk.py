"""Single orientation of the parallel scalar after primitive of the uniform sharing."""
from v20treecalc import *
def raw():
    x,y,q,r,p,w=ring().gens()[:6]
    C=1+x;K=C*(1+y)-y
    U=x*(1+y)*(1+r)+r
    F=C*U+p*K*r
    T0=C*q*(1+y)+y
    T1=C*q*(1+y)+q*q*(1+y)
    T=T1+r*T0+w*(1+r)*T0
    return [(x,4,6),(1+y,3,8),(q,4,6),(1+r,3,7),
            (p,1,4),(1+p,-2,-8),(w,-1,1),(1+w,3,6),
            (K,1,-1),(U,2,-3),(F,-3,2),(T,-3,-8),
            (q*(1+y)+y,-1,2),(1+q,-1,2),(q*q*(1+y)-y,-1,0)]
def initial(N=7):
    D={}
    for f,i,k in raw():add(D,f,Mat([[k]]))
    K=Set(D);c,h=K.product([(f,i)for f,i,k in raw()])
    return D,{h:Mat([[c]]+[[0]]*N)}
def walk(N=7,order=(4,5,3,0,1,2)):
    D,A=initial(N);Z=mzv(N);C=Z.base
    for i,j in enumerate(order):
        L=Stage(D,order[i:])
        k=Set(D).lookup.get(L.x0)
        drop=k is None or all(u[k]>=0 for u in A)
        print('stage',j,L.n,L.s,L.r0,L.r1,len(A),drop,L.flags,flush=True)
        if j==0:
            print('Continue with v20jetdbl_poly.py for the common-denominator step.',flush=True)
            return L,C,A
        D,C=L.advance(C,Z,drop)
        A=forward(A,L)
        print('out',j,C.nrows(),len(A),'minimum',min(i for v in A.values()for i,row in enumerate(v.tolist())if any(row)),flush=True)
if __name__=='__main__':walk()
