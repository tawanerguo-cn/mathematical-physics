"""H(r) ordinary box on the extra r=1 pole of the measured 02 sector."""
from v20rvjet_bpoly import *
from v20rvjet_bsix import regular
import v20rvjet_acond as base_angle

def system_h():
    A,B,C,D,M,H=[s.diag(x,x)for x in base_angle.amatrix(1)]
    # Components are X,Y,(H-1)X,(H-1)Y, dH=-4b*((H-1)dlog r+dlog(1-r)).
    S=kron(s.diag(0,-4),s.eye(2))
    R=kron(s.Matrix([[0,0],[-4,0]]),s.eye(2))
    I=s.eye(4)
    V=[A+I,B+4*I+S,M,H,-8*I-S-R]
    K=s.eye(10)
    Y=[K[:4,:],K[4:8,:],s.zeros(4,10),s.zeros(4,10),None]
    Y[2][1,8]=1;Y[2][3,9]=1
    Y[4]=-V[4].inv()*sum((v*x for v,x in zip(V[:4],Y[:4])),s.zeros(4,10))
    out=[]
    roots={(0,1):(0,)*6,(0,2):(0,0,1,0,0,0),(0,3):(0,0,0,1,0,0),(0,4):(-1,0,0,0,0,0),
       (1,2):(0,0,0,1,0,0),(1,3):(0,0,1,0,0,0),(1,4):(-1,1,0,0,0,0),
       (2,4):(-1,0,0,0,1,0),(3,4):(-1,0,0,0,0,1)}
    for k,W in enumerate((-8*I-R,R,C+I,D-2*I,0*I,0*I)):
        def row(i):
            Z=W*Y[i]
            for l in range(5):
                if i==l or (i==2 and l==3):continue
                Z+=V[l]*(Y[i]-Y[l])*roots[min(i,l),max(i,l)][k]
            return Z
        out.append(s.Matrix.vstack(row(0),row(1),row(2)[1,:],row(2)[3,:]))
    return tuple(V),Y,tuple(out)

def push_h():
    U,Y,M=system_h()
    n=M[0].rows
    B=boxmat()+[s.zeros(4)]
    E=[kron(a,s.eye(4))+kron(s.eye(n),b0)for a,b0 in zip(M,B)]
    E[0]+=2*s.eye(4*n);E[1]+=5*s.eye(4*n)
    root=E[2:];d=4*n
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
class HBox(PolyBox):
    def __init__(self):
        self.j=1
        self.U,self.Y,self.Z,self.T=push_h()
        self.M=[tuple(map(mat,V))for V in (self.U,self.Z,self.T)]
def init_h():
    E=HBox()
    W=base_angle.initial_u(1)
    F=[]
    for w in W:
        v=s.Matrix([w[0],w[1],0,0,w[2],w[3],0,0,w[4],0])
        assert (E.Y[4]*v).applyfunc(s.expand).is_zero_matrix
        F.append(kron(v,s.Matrix([1,1,1,0])))
    V=moments(E.Z[0],E.Z[1],F)
    return E,[w.col_join(s.zeros(w.rows,1))for w in V]
def level_h(D0,level):
    """Push the tangential seed as rational vectors, combining like constants first."""
    M,d,A,P,B,H,Y=D0
    D=[defaultdict(lambda:Mat(d,1)) for _ in range(3)]
    seed=split(Y[level])
    assert all(not P*z for z in seed.values())
    for n in range(level):
        for c,x in split(Y[level-1-n]).items():
            work={():x}
            for depth in range(n):
                work={(i,)+w:z for w,v in work.items() for i,T in enumerate(M) if (z:=T*v)}
            for w,v in work.items():
                for i in range(3):
                    for term in s.Add.make_args(s.expand(c*regular((i,)+w))):
                        if term:
                            a,z=term.as_coeff_Mul()
                            D[i][z]+=v*Q(str(a))
    endpoint=defaultdict(lambda:Mat(d,1))
    endpoint.update(seed)
    for i in range(3):
        for c,v in D[i].items():
            endpoint[c]+=M[i]*v
    assert all(not H*v for v in endpoint.values())
    for c,v in seed.items():
        D[0][c]+=A*v
    for c,v in endpoint.items():
        D[1][c]-=B*v
    for c in set().union(*D):
        assert not sum((T*R[c] for T,R in zip(M,D)),Mat(d,1))
    return s.Matrix.vstack(*(assemble(R,d) for R in D))



def kernel_h():
    path0=results/'v20rvjet_box_Kh.json'
    if path0.exists():
        return [s.Matrix([s.sympify(x)for x in row]) for row in json.loads(path0.read_text(encoding='utf8'))]
    E,Y=init_h()
    M=E.M[2];d=M[0].nrows()
    A,P=inv(M[0]);B,H=inv(M[1])
    K=[]
    for lev in range(7):
        K.append(level_h((M,d,A,P,B,H,Y),lev))
        print('H level',lev,'size',d,flush=True)
    path0.write_text(json.dumps([list(map(str,w))for w in K])+'\n',encoding='utf-8')
    return K
if __name__=='__main__':kernel_h()

