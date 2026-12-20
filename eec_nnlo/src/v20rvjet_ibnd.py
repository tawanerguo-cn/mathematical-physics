"""Regular and collision pieces at t=0 of the i=1 eikonal moments."""
from v20rvjet_ix import *
def timesv(v,g):
    return [sum((v[i]*g[n-i]for i in range(n+1)),s.zeros(v[0].rows,1)).applyfunc(s.expand)for n in range(N+1)]
def addv(*args):
    return [sum(r[1:],r[0]).applyfunc(s.expand)for r in zip(*args)]
def vstack(*args):
    return [s.Matrix.vstack(*a)for a in zip(*args)]
def sinfac(x):
    return [g/x for g in reg(gamma(((1,x),(1,-x)))[1])]
def bndw(j,omega,raw=False):
    a,c,A,C,r=slope_i(j)
    n=3 if c else 2
    u0=gamma_series(((0,A+a),(1,C+c)),((1,A+a+C+c),))
    u1=gamma_series(((1,A+a),(0,C+c)),((1,A+a+C+c),))
    pp=s.Matrix([1,-1,1][:n])
    B0=[pp*w for w in u0];B1=[-pp*w for w in u1]
    I=im(A,0,a,0)if a else [s.S.Zero]*(N+1)
    Y=[v-w for v,w in zip(im(A,0,a,-1),im(A,1,a,-1))]
    D0=[s.Matrix([i,y,i][:n])for i,y in zip(I,Y)]
    F=im(C,0,c,0)if c else [s.S.Zero]*(N+1)
    Z=[v-w for v,w in zip(im(C,0,c,-1),im(C,1,c,-1))]
    D1=[s.Matrix([-f,f,z][:n])for f,z in zip(F,Z)]
    if raw:return B0,B1,D0,D1
    W0=addv(B0,D0);W1=addv(B1,D1)
    if not omega:return vstack(W0,W1)
    L=[s.Matrix([1,-1,-1][:n])*v for v in sinfac(C)]
    return vstack(W0,W1,addv(W1,L))

def corr(j):
    assert j==1
    a,c,A,C,r=slope_i(j)
    B0,B1,D0,D1=bndw(j,True,True)
    neg=lambda x:[-f for f in sinfac(x)]
    V0=addv(timesv(B0,neg(1)),timesv(D0,neg(1+A+a)))
    V1=addv(timesv(B1,neg(1)),timesv(D1,neg(1+C+c)))
    I=im(1,0,c,0);J=im(1,0,c,-1);E=im(1,1,c,-1)
    D=[s.Matrix([i,-i,j0-e]) for i,j0,e in zip(I,J,E)]
    U=timesv(D,sinfac(2+c))
    L=[s.zeros(6,1).col_join(w)for w in U]
    g,G=gamma(((1,1),(1,1+c),(0,-2-c),(0,-1-c),(0,-1-c)),((0,-2-2*c),))
    z=(g*b*b).series(N)
    J=[s.expand(sum((reg(G)[m-k]*v0 for k,v0 in z.items()if k<=m),s.S.Zero))for m in range(N+1)]
    W=addv(timesv(B1,neg(1)),[-s.Matrix([1,-1,0])*f for f in J])
    return L,vstack(V0,V1,W)

def tensor(v):
    H=reg(gamma(((1,2),(1,-1)),((1,1),))[1])
    E=[s.Matrix([1,1,2,0,0,0])*int(i==0)-s.Matrix([0,0,1,0,0,0])*H[i]for i in range(N+1)]
    return [sum((kron(v[i],E[n-i])for i in range(n+1)),s.zeros(v[0].rows*6,1)).applyfunc(s.expand)for n in range(N+1)]
def seed(j,omega):
    M,X,U,F=us(j,omega)
    v=tensor(bndw(j,omega))
    HH=U[0]+(U[3]if len(U)==4 else 0*U[0])
    W=moments(HH,U[1],v)
    d=U[0].rows
    V0=[w[:d,:] for w in W]
    V1=[w[d:,:] for w in W]
    V2=[s.zeros(d,1)]*(N+1)
    if len(U)==4:
        L,Z=corr(j)
        V0=addv(V0,tensor(L))
        V3=addv([w[:d,:]for w in W],tensor(Z))
        out=vstack(V0,V1,V2,V3)
    else:out=vstack(V0,V1,V2)
    for i,Y in enumerate(out):
        z=sum((u*Y[k*d:(k+1)*d,:]for k,u in enumerate(U)),s.zeros(d,1)).applyfunc(s.expand)
        if not z.is_zero_matrix:
            print('IBP failed',i,[(k,v)for k,v in enumerate(z)if v][:6],flush=True)
            break
    return F,out
if __name__=='__main__':
    for j in (1,0,2):
        t=time.time()
        for omega in (True,False):
            f,k=seed(j,omega)
            print(j,omega,k[0].rows,time.time()-t,flush=True)
