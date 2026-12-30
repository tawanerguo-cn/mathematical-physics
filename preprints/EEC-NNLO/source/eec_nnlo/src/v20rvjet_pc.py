"""Angular H_sigma(p/(1-f)) insertion in contracted triangles 0 and 2."""
from v20rvjet_bwmat import coll,conv
from v20rvjet_ireduce import *
from v20jric_reduce import Fast
from v20jpent_last import last
from v20jpent_alltwo import two_eik,zero_eik
from v20rvjet_bweight import asc,ad0,ad1,am,aadd
from v20rvjet_bwsolve import act,basis_vec,m,plus,scale

def slopes_m(j):
    sig=1-3*j
    return s.Matrix([[0,0],[-sig,0]]),s.diag(-3*j,-1)
def sel(j):return (0,1,2,4,5)if j else (0,1,2,5)
def mij(j):
    a,c=slopes_m(j);I=s.eye(2);out=[]
    for k in range(6):
        w,W,u,U,h,f=[s.S.Half*int(i==k) for i in range(6)]
        p=w-W;v=u-U;Q0=w+W+u+U;R=w+W-u-U
        Z=s.Matrix.vstack(s.Matrix.hstack((a+c)*Q0,-a*(p-v),-c*(p+v)),
            s.Matrix.hstack((2*I+a+c)*(p-v),-(a+2*I)*Q0+4*(I+a)*h,-c*R),
            s.Matrix.hstack((2*I+a+c)*(p+v),-a*R,-(c+2*I)*Q0+4*(I+c)*f))
        keep=sel(j)
        assert Z.extract(keep,[i for i in range(6)if i not in keep]).is_zero_matrix
        out.append(Z.extract(keep,keep))
    return tuple(out)
def dimensions(i,j):
    return (2 if i==0 else 1),(1 if i==0 else 3),len(sel(j))
def wmat(i,j):
    h,l,n=dimensions(i,j);d=h*n;I=s.eye(d)
    L,R,G,H,D,F=[kron(x,s.eye(h))for x in mij(j)]
    L+=4*I;R+=(4-3*j)*I
    if not i:
        L+=kron(s.eye(n),s.Matrix([[-1,1],[0,0]]))
        R+=kron(s.eye(n),s.diag(1,0))
    M=(L,R,D,F,0*I)
    v=3*d+h
    W=s.eye(v);X=[W[:d,:],W[d:2*d,:],s.zeros(d,v),s.zeros(d,v),W[2*d:3*d,:]]
    V=-L*X[0]-R*X[1]
    for k,a in enumerate(sel(j)):
        if a in (2,4):
            for b0 in range(k*h,(k+1)*h):
                X[2 if a==2 else 3][b0,:]=V[b0,:]/(D if a==2 else F)[b0,b0]
        if a==5:X[3][k*h:(k+1)*h,:]=W[3*d:,:]
    out=[]
    for k,S in enumerate((2*I,(5+int(i==0))*I,G+I,H+(1+3*j)*I,-8*I,0*I)):
        def row(idx):
            T=S*X[idx]
            for a in range(5):
                if a==idx or {a,idx}=={2,3}:continue
                T+=M[a]*(X[idx]-X[a])*deltai(0,idx,a)[1][k]
            return T
        out.append(s.Matrix.vstack(row(0),row(1),row(4),row(3)[d-h:,:]))
    return M,X,tuple(out)
def psys(i,j):
    h,l,n=dimensions(i,j)
    M,X,W=wmat(i,j)
    d=W[0].rows
    G=xp(True)if i else [s.zeros(1)]*5
    if i:G=[a.extract([0,1,5],[0,1,5])for a in G]
    E=[kron(w,s.eye(l))+kron(s.eye(d),g)for w,g in zip(W,[*G,s.zeros(l)])]
    d*=l
    U=E[2:]
    assert j or E[5].is_zero_matrix
    T=[s.diag(*(len(U)*[Z])) for Z in (E[0]+E[4],E[1],E[5])]
    for a in range(len(U)):
        for f in range(len(U)):
            if f==a:continue
            for k,c in enumerate(deltai(1,a,f)[1]):
                if c:
                    T[k][a*d:(a+1)*d,a*d:(a+1)*d]+=c*U[f]
                    T[k][a*d:(a+1)*d,f*d:(f+1)*d]-=c*U[f]
    return M,X,U,T
class PEuler(Fast):
    def __init__(self,i,j):
        self.j=j
        self.U,self.Y,self.Z,self.T=psys(i,j)
        self.M=[tuple(map(mat,V))for V in (self.U,self.Z,self.T)]
def zeta_vec(sig):return [0,0]+[-(-sig)**k*s.zeta(k)for k in range(2,7)]
def first_bnd(i,j):
    A,C=slopes_m(j);sig=1-3*j
    h,l,n=dimensions(i,j)
    I=s.eye(2)
    L=kron(A+4*I,s.eye(h))
    R=kron(C+(4-3*j)*I,s.eye(h))
    if not i:
        L+=kron(I,s.Matrix([[-1,1],[0,0]]))
        R+=kron(I,s.diag(1,0))
    seed=[kron(s.Matrix([int(k==0),z]),s.ones(h,1))for k,z in enumerate(zeta_vec(sig))]
    M=moments(L,R,seed)
    g=reg(gamma(((1,1),(1,-1)))[1])
    out=[]
    for it in range(h):
        J=int(not i and it==0)
        C0=4-3*j+J
        O=g if J else [1]+[0]*6
        d0=coll(4,0)
        d1=coll(C0,-3*j)
        e=sinfac(C0)
        rows0=[]
        for n0 in range(7):
            B=[]
            for row in (0,1,4):
                for q in sel(j):
                    is_h=q%2
                    sign0=-1 if q==2 else 1
                    v=sign0*M[n0][(int(row!=0)*2+is_h)*h+it]
                    if row==0:
                        if q==2:v+=d0[2][0][n0]-d0[1][0][n0]
                        if q in (1,5):v-=sig*d0[0][1][n0]
                    elif not is_h:
                        if q==4:
                            v+=conv(O,[a-c for a,c in zip(d1[2][0],d1[1][0])])[n0]
                        else:v-=sign0*conv(O,d1[0][0])[n0]
                        if row==4:v+=(1 if not q else -1)*conv(O,e)[n0]
                    B.append(s.expand(v))
            B.append(M[n0][3*h+it])
            rows0.append(B)
        out.append(rows0)
    return [kron(s.Matrix([a for x in zip(*(D[k]for D in out))for a in x]),s.Matrix([1,1,0])if i else s.ones(1,1)) for k in range(7)]
def diagnose(i,j):
    E=PEuler(i,j)
    M,X,W=wmat(i,j)
    B=first_bnd(i,j)
    U=E.Z
    H=U[0]+(U[3]if j else 0*U[0])
    print(i,j,H.rows,'left null',H.rows-H.rank(),flush=True)
    V=moments(H,U[1],B)
    print('moments',i,j,V[0].rows,flush=True)
    return V
if __name__=='__main__':
    for i,j in [(2,0),(2,1),(0,0),(0,1)]:diagnose(i,j)

