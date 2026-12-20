"""Nonresonant and finite part boundary limits for the p charts."""
from v20rvjet_pres import *
from v20rvjet_bh import level_h as template
from v20rvjet_afinal import inv,assemble,split
from v20jric_exact import letter

def seed_nonres(i,j):
    assert i or not j
    U,H,P,Q1=proj(i,j)
    h,l,n=dimensions(i,j)
    d=U[0].rows
    B=first_bnd(i,j)
    V=moments(U[0]+U[3],U[1],B)
    if j:
        L,Z=corr(1)
        def lift(w):
            return kron(s.Matrix([*w[0:1,:],0,w[1],w[2],0]),s.Matrix([1,1,0]))
    values=[]
    for k,T in enumerate(V):
        a,b0=s.Matrix(T[:d,:]),s.Matrix(T[d:,:])
        if j:a[2*n*l:3*n*l,:]+=lift(L[k][6:,:])
        c=s.Matrix(P[3*d:,3*d:]*a)
        if j:
            u=(U[0]*a+U[1]*b0).applyfunc(s.expand)
            h0=(3*n-2)*l
            c[:l,:]=u[h0:h0+l,:]/4
        V0=s.Matrix.vstack(a,b0,s.zeros(d,1),c)
        delta=(U[0]*a+U[1]*b0+U[3]*(Q1[3*d:,3*d:]*c)).applyfunc(s.expand)
        assert delta.is_zero_matrix,(i,j,k,delta)
        values.append(V0)
    return H,values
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
                    for term in s.Add.make_args(s.expand(c*letter((i,)+w))):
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



def calc(i,j):
    U,H,P,Q1=proj(i,j)
    print('projected',i,j,H[0].rows,flush=True)
    verify(i,j)
    H,init=seed_nonres(i,j)
    print('boundary',i,j,flush=True)
    M=tuple(map(mat,H));d=M[0].nrows()
    A,C=inv(M[0]);B,D=inv(M[1])
    K=[]
    for lev in range(7):
        W=level_h((M,d,A,C,B,D,init),lev)
        K.append(s.Matrix.vstack(*(Q1*W[x*d:(x+1)*d,:] for x in range(3))).applyfunc(s.expand))
        print('level',i,j,lev,flush=True)
    f=compute(f'pc{i}',j,K)
    print(i,j,f,flush=True)
    (results/f'v20rvjet_pc{i}_{j}.json').write_text(json.dumps(f,indent=2,default=str)+'\n',encoding='utf8')
if __name__=='__main__':
    for tag in sys.argv[1:]or ['00','20','21']:calc(*map(int,tag))

