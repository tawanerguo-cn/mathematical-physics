"""Common outer d=1/v for both triangles of the RR four-cycle square."""
from v20rfperiods import *
from v20stage import add

def chart(j,low):
    x,_,r,s,_,_,w,a,v,*_=ring().gens()
    W=1+w;V=1+v;A=1+a;X=1+x;S=1+s
    T,N,B,M=(v+w*V,v*W,V,v)if low else(W*V,v,V,v)
    P=N*M+s*A*T*B
    J=(x*(T-N)*B+(B-M)*T)if j==3 else(s*X*B*T+x*B*N+T*M)
    # b twist before and after transferring t,d.
    D={}
    for f,n in [(r,1),(1+r,-2),(x,4),(X,-8),(s,0),(S,-7),(a,1),(A,-3),
                (T-N,2),(B-M,2),(T,-4),(B,-4),(P,2),(J,0),(w,0),(v,0)]:
        add(D,f,eye(1),n)
    return D

def setup_v(j,low,N):
    order=(2,0,3,7,6,8)if j==3 else (2,7,0,3,6,8)
    D=chart(j,low)
    Z=MZV(N);C=Z.base
    stages=[]
    for i,k in enumerate(order):
        L=Stage(D,order[i:])
        stages.append(L)
        if i==5:break
        D,C=L.advance(C,Z)
    assert roots(L)==(0,-1,Q(-1,2))
    return Z,C,stages

def basis(X):
    R,m=X.rref()
    return rows(R,range(m))if m else Mat(0,X.ncols())
def stable(F,Ds):
    B=basis(F)
    while True:
        Y=basis(join(B,*(B*M for M in Ds)))
        if Y.nrows()==B.nrows():return B
        B=Y
def joint(F,G):return join(F.transpose(),G.transpose()).transpose()
def square(j,N=6,show=False):
    A=setup_v(j,False,N)
    B=setup_v(j,True,N)
    for low,(Z,C,T)in enumerate([A,B]):
        if show:
            print(j,low)
            for i,L in enumerate(T):
                print(i,L.n,L.r0,L.r1, [str(pp(k))for k in L.keys])
    return A,B
def load(j,tag,N=7):
    p=results/f'v20rfperiods_{j}_{tag}_{N}.json'
    return {(k,u):Mat([[Q(t)]for t in W])for k,u,W in json.loads(p.read_text(encoding='utf8'))}
def image(L,R,free):
    return [R*L.blocks[i]if i in free else R*L.M[i]*L.blocks[i]if i<L.s else R*L.H1 for i in range(L.q)]
def projective(A):
    R=basis(A)
    return R,pivot(R,R.nrows())
def rowmap(R,K,M):
    p=columns(R*M,K)
    assert p*R==R*M
    return p
def intermediate(j,T):
    R=eye(1)
    for i,L in enumerate(T[:4]):
        free=list(range(L.s))if i<3 else [0,1]
        R=basis(join(*image(L,R,free))*L.E)
        assert stable(R,L.outconn.values()).nrows()==R.nrows()
    return R
def merged(j,N=7,charts=None):
    (Z,C,T),(Y,F,B)=square(j,N) if charts is None else charts
    L=T[4];H=B[4]
    X,V=L.M,H.M
    R=intermediate(j,T)
    E,G=eye(1),eye(1)
    # root orders coincide in the two triangular charts.
    for i in range(4):
        E=join(*(E*b*T[i].E for b in T[i].blocks))
        G=join(*(G*b*B[i].E for b in B[i].blocks))
    A=basis(joint(E,G))
    n=L.n
    assert A.nrows()==n and columns(A,range(n))==eye(n)
    W=columns(A,range(n,2*n))
    P=pivot(R,R.nrows())
    m=R.nrows()
    U=R*W
    w,v=ring().gens()[6],ring().gens()[8]
    m_h,m_T,m_t,m_q=L.M
    m_D=L.D[fkey(1+v)]-m_h-m_T
    m_d=-L.D[fkey(v)]-m_t-m_T-m_h-2*m_q-m_D
    K=[rowmap(R,P,t)for t in(m_t,m_T,m_h,m_q,m_d,m_D)]
    t,T1,h,q,d,D=K
    rad=t+h+q+d
    assert not (h*h+8*h) and not(q*q+4*q)
    assert not (rad*h-h*rad)and not(rad*q-q*rad)
    assert not (U*V[0]-t*U) and not (U*V[2]-T1*U) and not(U*V[3]-q*U)
    # unsplit fibre kernels 0,-1,d,-d/(d+1),boundary at infinity
    e=[R*L.blocks[i]*L.E for i in (2,1,0,3,4)]
    g=[U*z*H.E for z in (H.blocks[0]-H.blocks[1],H.blocks[2]-H.blocks[1],-H.blocks[1],H.blocks[3]-H.blocks[1],zero(n,H.dim))]
    A0=join(*e);B0=join(*g)
    # Only collision-compatible simple poles on h and q.
    J=eye(5*m)
    M=join(rows(J,range(2*m)),h*rows(J,range(2*m,3*m)),q*rows(J,range(3*m,4*m)),rows(J,range(4*m,5*m)))
    raw=joint(A0,B0)
    U0=joint(M*A0,M*B0)
    def concat(B,G):
        return joint(join(B,zero(G.nrows(),B.ncols())),join(zero(B.nrows(),G.ncols()),G))
    ML=[concat(a,b)for a,b in zip(T[5].M,B[5].M)]
    DX,base,hook=subspace(dict(enumerate(ML)),join(C,F))
    V0,cols=projective(U0*hook)
    Mleft=columns(U0*hook,cols)
    assert Mleft*V0==U0*hook
    U_all=[rowmap(V0,cols,x)for x in DX.values()]
    piv=pivot(hook.transpose(),hook.ncols())
    assert rows(hook,piv)==eye(len(piv))
    LZ=load(j,0,N);LW=load(j,'low',N)
    print('dimensions',j,m,V0.nrows(),'ranks',[z.rank()for z in U_all],flush=True)
    proj={}
    for k in sorted(set(LZ)|set(LW)):
        a,b=LZ.get(k,zero(T[5].dim,1)),LW.get(k,zero(B[5].dim,1))
        vec=[]
        for x,y in zip(T[5].blocks,B[5].blocks):
            pair=join(x*a,y*b)
            restricted=rows(pair,piv)
            assert hook*restricted==pair
            vec.append(V0*restricted)
        if any(vec):proj[k]=vec
    return K,U_all,proj,Mleft
def generate(j,N=7):
    for low,tag in ((False,0),(True,'low')):
        Z,C,stages=setup_v(j,low,N)
        A=anti(Z,C,stages[-1],N)
        p=results/f'v20rfperiods_{j}_{tag}_{N}.json'
        rows=[[k,u,[str(x[0])for x in w.tolist()]]for (k,u),w in A.items()]
        p.write_text(json.dumps(rows,separators=(',',':'))+'\n',encoding='utf8')
        print(j,tag,len(rows),flush=True)

if __name__=='__main__':
    guard(550)
    for j in(3,12):generate(j)

