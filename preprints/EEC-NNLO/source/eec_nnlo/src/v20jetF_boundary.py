"""q -> 1 boundary of the dlog basis, weighted with b^2."""
from v20jetF_reduce import s,systems,push,planes
from v20jetind_boundary import mul,horizontal,beta,N

def halfline(M,L,C,rho):
    H=-M-L
    I=horizontal(M,H,C,rho)
    J=[(H.inv()*M*v).applyfunc(s.expand) for v in I]
    return [i+j for i,j in zip(I,J)],J

def seed(small):
    # Hard A limit at B=0, or B dependence of the A=(1-q)u region.
    M=s.Matrix([[1,0],[1,0]])
    H=s.diag(-3,0)
    I=s.eye(2)
    C=[s.ones(2,1)]+[s.zeros(2,1)]*N
    return halfline(M if small else M-2*I,H-2*I if small else H,C,1 if small else -1)

def hard():
    A,B=planes()
    X=(A[0]+A[2],A[1],A[3])
    # A roots 0,-1,-1-B. Varying differences are 1+B and B.
    P=s.diag(*([B[0]]*3))
    R=s.diag(*([B[1]+B[2]]*3))
    for M,i,j in ((P,1,2),(R,0,2)):
        for a,c in ((i,j),(j,i)):
            M[4*a:4*a+4,4*a:4*a+4]+=X[c]
            M[4*a:4*a+4,4*c:4*c+4]-=X[c]
    U,V=seed(False)
    C=[]
    for u,v in zip(U,V):
        w=s.Matrix([u[0],u[0],u[1],u[1]]+[v[0],v[0],v[1],v[1]]*2)
        assert (P*w-w).applyfunc(s.expand).is_zero_matrix
        C.append(w)
    return halfline(P,R,C,1)

def boundary():
    Z=beta(1,1)
    U,V=seed(True)
    W,H=hard()
    X=systems()[-1][1]
    out={rho:[s.zeros(64,1) for _ in range(N+1)]for rho in (5,6)}
    for i in range(4):
        for j in range(4):
            a=[0,1,0,2][i]
            for k in range(4):
                off=16*j+4*i+k
                hardB=H if j else W
                softB=V if j else U
                c=mul(Z,[t[k%2] for t in softB])
                for n in range(N+1):
                    out[6][n][off]=hardB[n][4*a+k]
                    if i in (0,2):out[5][n][off]=c[n]/(1 if i==0 else 2)
    for rho,L in out.items():
        for j,w in enumerate(L):
            d=(X*w-rho*w).applyfunc(s.expand)
            assert d.is_zero_matrix,(rho,j,[(k,q)for k,q in enumerate(d)if q][:3])
    return out
def left_boundary():
    """q=0, including the additional B ~ q^2 contribution at pole j=3."""
    from v20jetpair_exact import gamma_ratio
    hard0,hard1=hard()
    soft0,soft1=seed(True)
    norm=beta(1,1)
    ultra=[-v for v in gamma_ratio((1,-1),())]
    out={rho:[s.zeros(64,1)for _ in range(N+1)] for rho in (5,6)}
    for i in range(4):
        for j in range(4):
            for k in range(4):
                g=(0,2,1,3)[k]
                off=j*16+i*4+k
                a=int(j==1)
                x=soft0 if i==0 else soft1
                c=mul(norm,[v[g%2]for v in x])
                d=mul(ultra,[v[g%2]for v in x])
                for n in range(N+1):
                    if i<3:
                        h=(hard0 if i==0 else hard1)[n][4*a+g]
                    else:
                        u=(hard0 if a else hard1)[n]
                        h=u[4*a+g]-u[8+g]
                    out[6][n][off]=h+(d[n] if j==3 else 0)
                    if j!=1:out[5][n][off]=c[n]/(2 if j==2 else 1)
    for rho,L in out.items():
        for j,w in enumerate(L):
            d=(systems()[-1][0]*w-rho*w).applyfunc(s.expand)
            assert d.is_zero_matrix,(rho,j,[(k,q)for k,q in enumerate(d)if q][:3])
    return out

if __name__=='__main__':
    C=boundary()
    print([v[0].T for v in C.values()])
