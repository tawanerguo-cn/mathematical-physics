"""An extra H_sigma(p/(p+q)) in the two q-pole projections."""
from v20rvjet_bh import HBox,base_angle,level_h
from v20rvjet_bpoly import *
def qpush(j):
    sig=1 if j==2 else -2
    C=s.diag(0,-sig)
    D=s.Matrix([[0,0],[-sig,0]])
    U,Y,M=base_angle.system_u(j)
    n=M[0].rows
    B=[s.zeros(4)for i in range(6)]
    for i,m in enumerate(boxmat()):
        for k,e in enumerate(adj(tuple(int(i==h)for h in range(5)),1)):B[k]+=e*m
    E=[kron(a,s.eye(4))+kron(s.eye(n),b0)for a,b0 in zip(M,B)]
    E[0]+=2*s.eye(4*n);E[1]+=5*s.eye(4*n)
    E=[kron(s.eye(2),a)+kron(H,s.eye(4*n))for a,H in zip(E,(C,D,0*C,C,-C-D,0*C))]
    root=E[2:];d=8*n
    E0=E[0]+E[4]+E[5]
    F=[s.diag(*(4*[v]))for v in (E0,E[1],s.zeros(d))]
    for i in range(4):
        for l in range(4):
            if i==l:continue
            for k,coeff in enumerate(delta(1,i,l)[1]):
                if coeff:
                    F[k][i*d:(i+1)*d,i*d:(i+1)*d]+=coeff*root[l]
                    F[k][i*d:(i+1)*d,l*d:(l+1)*d]-=coeff*root[l]
    return U,Y,root,F
class QBox(PolyBox):
    def __init__(self,j):
        self.j=j
        self.U,self.Y,self.Z,self.T=qpush(j)
        self.M=[tuple(map(mat,V))for V in (self.U,self.Z,self.T)]
def qinit(j):
    E=QBox(j)
    W=base_angle.initial_u(j)
    G=reg(gamma(((1,1),(1,-1)))[1])
    F=[kron(w,s.Matrix([1,1,1,0])) for w in W]
    y=s.Matrix([0,0,0,1])
    for n in range(len(F)):
        for m in range(1,n+1):F[n]+=G[m]*kron(W[n-m],y)
    V=moments(E.Z[0],E.Z[1],[w.col_join(s.zeros(w.rows,1))for w in F])
    return E,[w.col_join(s.zeros(w.rows,1))for w in V]
def kernel_q(j):
    path0=results/f'v20rvjet_box_Kq{j}.json'
    if path0.exists():
        return [s.Matrix([s.sympify(x)for x in row]) for row in json.loads(path0.read_text(encoding='utf8'))]
    E,Y=qinit(j)
    M=E.M[2];d=M[0].nrows()
    A,P=inv(M[0]);B,H=inv(M[1])
    K=[]
    for lev in range(7):
        K.append(level_h((M,d,A,P,B,H,Y),lev))
        print('H level',lev,'size',d,flush=True)
    path0.write_text(json.dumps([list(map(str,w))for w in K])+'\n',encoding='utf-8')
    return K
if __name__=='__main__':
    for j in (2,1):kernel_q(j)

