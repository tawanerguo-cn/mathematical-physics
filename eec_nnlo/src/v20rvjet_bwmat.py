"""Angular H4(w) and H4(1-1/w) as a matrix-valued conditional moment."""
from v20rvjet_bpoly import *
from v20rvjet_bh import level_h
def slopes_m(tag):
    S=s.diag(0,-4)
    D=s.Matrix([[0,0],[-4,0]])
    I=s.eye(2)
    if tag=='v':return 3*I+S,D
    if tag=='z':return 3*I-S-D,3*I+S
    raise ValueError(tag)
def matrix_ang(tag):
    a,c=slopes_m(tag)
    I=s.eye(2)
    mats=[]
    for k in range(6):
        u,U,z,Z,h,f=[s.S.Half*int(i==k)for i in range(6)]
        p=u-U;v=z-Z;Q=u+U+z+Z;r=u+U-z-Z
        L=s.Matrix.vstack(
            s.Matrix.hstack((a+c)*Q,a*(p-v),-c*(p+v)),
            s.Matrix.hstack(-(2*I+a+c)*(p-v),-(a+2*I)*Q+4*(I+a)*h,c*r),
            s.Matrix.hstack((2*I+a+c)*(p+v),a*r,-(c+2*I)*Q+4*(I+c)*f))
        mats.append(L)
    return tuple(mats)
def usys(tag):
    j=1 if tag=='v'else 0
    A,B,C,D,M,H=matrix_ang(tag)
    I=s.eye(6)
    V=[A+I,B+I*(1+3*j),M,H,-8*I]
    K=s.eye(16)
    Y=[K[:6,:],K[6:12,:],s.zeros(6,16),s.zeros(6,16),None]
    Y[2][2:4,12:14]=s.eye(2)
    Y[3][4:6,14:16]=s.eye(2)
    Y[4]=sum((v*x for v,x in zip(V[:4],Y[:4])),s.zeros(6,16))/8
    out=[]
    roots={(0,1):(0,)*6,(0,2):(0,0,1,0,0,0),(0,3):(0,0,0,1,0,0),(0,4):(-1,0,0,0,0,0),
       (1,2):(0,0,0,1,0,0),(1,3):(0,0,1,0,0,0),(1,4):(-1,1,0,0,0,0),
       (2,4):(-1,0,0,0,1,0),(3,4):(-1,0,0,0,0,1)}
    for k,W in enumerate((-8*I,0*I,C+I,D+(1-3*j)*I,0*I,0*I)):
        def row(i):
            Z=W*Y[i]
            for l in range(5):
                if i==l or {i,l}=={2,3}:continue
                Z+=V[l]*(Y[i]-Y[l])*roots[min(i,l),max(i,l)][k]
            return Z
        out.append(s.Matrix.vstack(row(0),row(1),row(2)[2:4,:],row(3)[4:6,:]))
    return tuple(V),Y,tuple(out)
def wpush(tag):
    U,Y,M=usys(tag)
    flip=tag=='z'
    n=M[0].rows
    B=[s.zeros(4)for i in range(6)]
    for i,m in enumerate(boxmat()):
        for k,e in enumerate(adj(tuple(int(i==h)for h in range(5)),flip)):B[k]+=e*m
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
class WBox(PolyBox):
    def __init__(self,tag):
        self.j=1 if tag=='v'else 0
        self.U,self.Y,self.Z,self.T=wpush(tag)
        self.M=[tuple(map(mat,V))for V in (self.U,self.Z,self.T)]
def conv(a,g):
    return [s.expand(sum(x*g[n-m]for m,x in enumerate(a[:n+1])))for n in range(7)]
def mixv(a,g):
    return [s.expand(x+y)for x,y in zip(a,g)]
def profile(tag):
    if tag=='v':
        return [s.S.Zero,0]+[-sign(n)*4**n*s.zeta(n)for n in range(2,7)]
    g=reg(gamma(((1,4),(1,-4)))[1])
    return [s.S.Zero]+g[1:]
@lru_cache(None)
def coll(p,a):
    A=s.Symbol('a')
    y=s.Integer(p)
    h=[A/y/(A+y),(y-1)/(1+A)/(A+y),(1+A+y)/y/(1+A)]
    G=reg(gamma(((1,1),(1,p),(1,1+a),(1,-a-p)),((1,1-p),(1,-a),(1,1+a+p)))[1])
    deriv=[0,0]+[sign(n)*s.zeta(n)*((1+a)**(n-1)-(-a-p)**(n-1)+(-a)**(n-1)-(1+a+p)**(n-1))for n in range(2,7)]
    L=conv(G,deriv)
    out=[]
    for v in h:
        c=v.subs(A,a);d=v.diff(A).subs(A,a)
        out.append(([s.expand(c*x)for x in G],[s.expand(c*w+d*x)for x,w in zip(G,L)]))
    return out
def angular_initial(tag):
    A,B=slopes_m(tag)
    left=profile('z')if tag=='z'else [s.S.Zero]*7
    seed=[s.Matrix([int(i==0),x])for i,x in enumerate(left)]
    V=moments(s.eye(2)+A,(1 if tag=='z'else 4)*s.eye(2)+B,seed)
    step=[]
    for side in (0,1):
        p=4 if tag=='v'and side else 1
        a=0 if p==4 else 3
        zer=coll(p,a)
        vals=[]
        for k,(x,d)in enumerate(zer):
            if tag=='v' and side:
                y=mixv(conv(profile(tag),x),[-4*t for t in d])
            elif tag=='z' and not side:
                y=mixv(conv(reg(gamma(((1,4),(1,-4)))[1]),coll(p,7)[k][0]),[-t for t in x])
            else:y=[s.S.Zero]*7
            vals.append((x,y))
        step.append(vals)
    Y=usys(tag)[1]
    out=[]
    for level,V0 in enumerate(V):
        bulk=[];edge=[]
        for side in (0,1):
            for k in range(3):
                for i in range(2):
                    d,f,h=(cell[i][level]for cell in step[side])
                    delta=f-h if k==1+side else d
                    bulk.append(s.expand(V0[2*side+i]+sign(side)*delta))
                    if k==1+side:edge.append(s.expand(V0[2*side+i]+sign(side)*f))
        X=s.Matrix(bulk+edge)
        d=(Y[4]*X).applyfunc(s.expand)
        assert d.is_zero_matrix,(tag,level,d)
        out.append(X)
    return out
def winit(tag):
    E=WBox(tag)
    W=angular_initial(tag)
    F=[kron(w,s.Matrix([1,1,1,0]))for w in W]
    if tag=='z':
        G=reg(gamma(((1,1),(1,-1)))[1])
        y=s.Matrix([0,0,0,1])
        for n in range(len(F)):
            for m in range(1,n+1):F[n]+=G[m]*kron(W[n-m],y)
    V=moments(E.Z[0],E.Z[1],F)
    return E,[w.col_join(s.zeros(w.rows,1))for w in V]
def kernel_w(tag):
    path0=results/f'v20rvjet_box_Kw{tag}.json'
    if path0.exists():
        return [s.Matrix([s.sympify(x)for x in row]) for row in json.loads(path0.read_text(encoding='utf8'))]
    E,Y=winit(tag)
    M=E.M[2];d=M[0].nrows()
    A,P=inv(M[0]);B,H=inv(M[1])
    K=[]
    for lev in range(7):
        K.append(level_h((M,d,A,P,B,H,Y),lev))
        print('H level',lev,'size',d,flush=True)
    path0.write_text(json.dumps([list(map(str,w))for w in K])+'\n',encoding='utf-8')
    return K
if __name__=='__main__':
    for tag in sys.argv[1:]or ('v','z'):
        print(tag,angular_initial(tag)[0],flush=True)
        kernel_w(tag)

