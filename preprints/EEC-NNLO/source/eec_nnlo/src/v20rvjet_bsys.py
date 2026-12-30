"""Three-component ordinary box. Reference p or q, even for a vanishing exponent."""
from v20rvjet_afinal import *
from v20rvjet_rat import N as CAP
def slopes(j):return ((3,3),(3,0),(0,3))[j]
@lru_cache(None)
def basis(j):
    a,c=slopes(j)
    return [0,1,2]
@lru_cache(None)
def amatrix(j):
    a,c=slopes(j)
    D=basis(j)
    mats=[]
    for k in range(6): # u,1-u,z,1-z,u-z,1-u-z
        d=[s.S.Half*int(i==k)for i in range(6)]
        u,U,z,Z,h,f=d
        p=u-U;v=z-Z;Q=u+U+z+Z;r=u+U-z-Z
        L=s.Matrix([[(a+c)*Q,a*(p-v),-c*(p+v)],
                    [-(2+a+c)*(p-v),-(a+2)*Q+4*(1+a)*h,c*r],
                    [(2+a+c)*(p+v),a*r,-(c+2)*Q+4*(1+c)*f]])
        mats.append(L.extract(D,D))
    return tuple(mats)

def boxmat():
    # dlog(t,1-t,z,1-z,1-tz)
    out=[]
    for i in range(5):
        A=s.zeros(4)
        A[1,1]=Ep[i];A[2,2]=Bv[i];A[3,3]=Lp[i]
        for k in range(3):
            A[3,k]=(sum_l[k][i]-Lp[i])*(1 if not k else -1)
        out.append(A)
    return out

def system_u(j):
    A,B,C,D,M,H=amatrix(j)
    n=A.rows;I=s.eye(n)
    V=[A+I,B+I*(1+3*int(j!=0)),M,H,-8*I]
    d=2*n+n-1
    K=s.eye(d)
    Y=[K[:n,:],K[n:2*n,:],s.zeros(n,d),s.zeros(n,d),None]
    for k in range(1,n):
        i=basis(j)[k]
        Y[i+1][k,2*n+k-1]=1
    Y[4]=sum((w*x for w,x in zip(V[:4],Y[:4])),s.zeros(n,d))/8
    out=[]
    # r=(0,1,z,1-z,1/t), dlog differences in bases E1...Er, 1-t(1-z)
    roots={(0,1):(0,)*6,(0,2):(0,0,1,0,0,0),(0,3):(0,0,0,1,0,0),(0,4):(-1,0,0,0,0,0),
       (1,2):(0,0,0,1,0,0),(1,3):(0,0,1,0,0,0),(1,4):(-1,1,0,0,0,0),
       (2,4):(-1,0,0,0,1,0),(3,4):(-1,0,0,0,0,1)}
    for k,S in enumerate((-8*I,0*I,C+I*(1-3*int(j==2)),D+I*(1-3*int(j==1)),0*I,0*I)):
        def row(i):
            R=S*Y[i]
            for l in range(5):
                if i==l:continue
                if {i,l}=={2,3}:
                    assert (V[l]*(Y[i]-Y[l]))[basis(j).index(i-1),:].is_zero_matrix
                    continue
                R+=V[l]*(Y[i]-Y[l])*roots[min(i,l),max(i,l)][k]
            return R
        W=row(0).col_join(row(1))
        for l in range(1,n):W=W.col_join(row(1+basis(j)[l])[l,:])
        out.append(W)
    return tuple(V),Y,tuple(out)

def gamma_series(a,d):
    if any(i<=0 and j==0 for i,j in d):return [s.S.Zero]*(N+1)
    v,G=gamma(a,d)
    w=(v*b).series(N)
    assert min(w,default=0)>=0
    return [s.expand(sum((reg(G)[i-k]*x for k,x in w.items()if k<=i),s.S.Zero))for i in range(N+1)]
def im(p,n,a,m):
    # p=n+p*b and exponent m+a*b on W
    return gamma_series(((1,1),(n,p),(1+m,1+a),(-n-m,-a-p)),((1-n,1-p),(-m,-a),(1+n+m,1+a+p)))
def initial_u(j):
    a,c=slopes(j)
    n=1+3*int(j!=0)
    Y=basis(j)
    q=[]
    for tag,pp,ss,vv in [(1,1,a,c),(-1,n,c,a)]:
        w=gamma_series(((0,pp+ss),(1,(n if tag==1 else 1)+vv)),((1,1+n+a+c),))
        d=im(pp,0,ss,0)if ss else [s.S.Zero]*(N+1)
        f=im(pp,1,ss,-1)
        h=im(pp,0,ss,-1)
        row=[]
        for k in Y:
            y=k==(1 if tag==1 else 2)
            row.append([s.expand(tag*(w[i]+(f[i]-h[i] if y else d[i])))for i in range(N+1)])
        edge=[s.expand(tag*(w[i]+f[i]))for i in range(N+1)]
        q.append((row,edge))
    z=q[0][0]+q[1][0]+[q[l-1][1]for l in Y[1:]]
    v=[s.Matrix(t)for t in zip(*z)]
    U,B,M=system_u(j)
    assert all((B[4]*x).applyfunc(s.expand).is_zero_matrix for x in v)
    return v


def adj(p,flip):
    i,j,k,l,m=p
    return (j+k,l,k,j,m,i-k-l)if flip else p+(0,)
def pushed_z(j,flip):
    U,Y,M=system_u(j)
    if j==2 or (j==1 and flip):
        z0=3-j
        for A in M:
            assert all(not A[k,z0] for k in range(A.rows)if k!=z0)
            A[z0,:]=s.zeros(1,A.cols)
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
class BoxAll(BoxEuler):
    def __init__(self,j,flip):
        self.j=j
        U,Y,Z,T=pushed_z(j,flip)
        self.U,self.Y,self.Z,self.T=U,Y,Z,T
        self.M=[tuple(map(mat,V))for V in (U,Z,T)]
@lru_cache(None)
def ang(j,n):
    a,c=[k*b for k in slopes(j)]
    if n==0:return {(0,0,0):R(1)}
    d=n-1;v=ang(j,d)
    p=asc(am(v),1+2*b+2*a+2*d+2*c)
    q=asc(v,-c)
    if d:r=asc(ad0(ad0(ang(j,d-1))),-a-d)
    elif a:r=asc(ad0({(0,0,basis(j).index(1)):R(1)}),-a)
    else:r={}
    if c:
        t=ad1({(0,0,basis(j).index(2)):R(1)})
        for l in range(d):t=aadd(t,asc(ad1(ad1(ang(j,l))),-1))
        r=aadd(r,asc(t,c))
    return asc(aadd(p,q,r),1/(1+2*b+a+c+d))
@lru_cache(None)
def angular_poly(j,x,y):
    assert x>=0 and y>=0,(j,x,y)
    return aadd(*(asc(ang(j,x+i),sign(i)*comb(y,i))for i in range(y+1)))

def boundary(q):
    j,flip=q
    E=BoxAll(j,flip)
    W=initial_u(j)
    if j==2 or (j==1 and flip):
        # W0^Y or W0^Z has diagonal-only evolution. The unreduced integrands
        # never contain this row. Its z=0 integral would be resonant.
        z0=3-j
        for A in system_u(j)[2]:
            assert all(not A[k,z0] for k in range(A.rows)if k!=z0)
        for v in W:v[z0]=0
    G=reg(gamma(((1,1),(1,-1)))[1])
    F=[kron(w,s.Matrix([1,1,1,0])) for w in W]
    if flip:
        y=s.Matrix([0,0,0,1])
        for n in range(len(F)):
            for m in range(1,n+1):F[n]+=G[m]*kron(W[n-m],y)
    V=moments(E.Z[0],E.Z[1],F)
    Y=[w.col_join(s.zeros(w.rows,1))for w in V]
    return E,Y
def high(j,cap=5):
    E,Y=boundary(j)
    M=E.M[2];d=M[0].nrows()
    A,P=inv(M[0]);B,H=inv(M[1])
    rows=[]
    for level in range(cap+1):
        seed=split(Y[level])
        reg0=[defaultdict(lambda:Mat(d,1))for _ in range(3)]
        for n in range(level):
            for c0,x in split(Y[level-n-1]).items():
                for w in product(range(3),repeat=n):
                    z=x
                    for k in reversed(w):z=M[k]*z
                    if not z:continue
                    for i in range(3):
                        p=Gt((i,)+w)
                        if p:reg0[i][c0*p]+=z
        endpoint=defaultdict(lambda:Mat(d,1));endpoint.update(seed)
        for i in range(3):
            for term,z in reg0[i].items():endpoint[term]+=M[i]*z
        assert all(not P*w for w in seed.values()),('t=0',j,level)
        e1=split(assemble(endpoint,d))
        assert all(not H*w for w in e1.values()),('t=1',j,level,[(term,(H*w).tolist()[:5])for term,w in e1.items()if H*w])
        for term,z in seed.items():reg0[0][term]+=A*z
        for term,z in e1.items():reg0[1][term]-=B*z
        v=[assemble(t,d)for t in reg0]
        assert sum((E.T[i]*v[i]for i in range(3)),s.zeros(d,1)).applyfunc(s.expand).is_zero_matrix
        rows.append(v[0].col_join(v[1]).col_join(v[2]))
    return rows

def table2(j,flip):
    name=results/f'v20rvjet_box_K{j}_{int(flip)}.json'
    if name.exists():return [s.Matrix([s.sympify(v)for v in X])for X in json.loads(name.read_text(encoding='utf-8'))]
    K=high((j,int(flip)))
    name.write_text(json.dumps([[str(v)for v in w]for w in K])+'\n',encoding='utf8')
    return K
if __name__=='__main__':
    t=time.time()
    for flip in (0,1):
        for j in range(3):
            K=table2(j,flip)
            print(j,flip,len(K),K[0].rows,time.time()-t,flush=True)

