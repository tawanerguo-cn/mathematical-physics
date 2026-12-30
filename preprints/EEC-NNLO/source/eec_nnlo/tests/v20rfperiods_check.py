"""Check deletion of all weight <=7 alternating periods of the physical RR cycles."""
from v20rfperiods_common import *

def null(M):
    R,p=projective(M)
    Z=eye(M.ncols())
    for i,row in enumerate(R.tolist()):
        for k,y in enumerate(row):Z[p[i],k]-=y
    return columns(Z,[i for i in range(M.ncols())if i not in p])

def collision(L,free,N,merged=None,old=None,target=None):
    """Transverse residue test. A collapsed exact row must annihilate every
    regular vector. Also certify that all rank losses before collisions are
    explained by constant derivatives and endpoint projections."""
    n=L.n
    V=eye(n)if old is None else null(old)
    M=join(*image(L,eye(n),free))
    def Z(i):return L.blocks[i]
    B=[]
    for i in range(L.s):
        if merged and i==merged[1]:continue
        P=Z(i)+Z(merged[1])if merged and i==merged[0]else Z(i)
        B.append(P.transpose()*V)
    if L.r1:B.append(L.H1.transpose()*L.P1*V)
    J=B[0]
    for B0 in B[1:]:J=joint(J,B0)
    # Constant primitive, zero left boundary or killed by the multiplier.
    U=null((L.P0*V).transpose()).transpose()
    E=U*L.H0*J if U.nrows()else Mat(0,J.ncols())
    projected=M*J
    quot=join(projected,E).rank()-E.rank()
    assert projected.nrows()==N.nrows()
    if target is None:
        assert quot==N.rank()
        # A zero projected combination is a constant derivative.
        assert join(E,null(N.transpose()).transpose()*projected).rank()==E.rank()
    else:
        B=N*null(target)
        lhs=join(projected,E)
        rhs=join(B,zero(E.nrows(),B.ncols()))if E.nrows()else B
        assert joint(lhs,rhs).rank()==lhs.rank()
        assert N.rank()-quot==target.rank()
    return (N.rank(),quot)

def lift(M,V):
    cols=pivot(M.transpose(),M.ncols())
    U=rows(M,cols).inv()*rows(V,cols)
    assert M*U==V
    return U

def atlas(j,T,K,W,N):
    data=[]
    for i,L in enumerate(T[:4]):
        free=list(range(L.s))if i<3 else[0,1]
        Z=join(*image(L,eye(L.n),free))*L.E
        if i==3:
            R=intermediate(j,T)
            Z=columns(Z,pivot(R,R.nrows()))
        data.append(collision(L,free,Z))
    # The first collision, before the last s or a integration.
    L=T[2 if j==3 else 1]
    target=T[3].M[2 if j==3 else 4]
    if j==12:
        # Before the x push the collision is a=0 with P, at sTB+1=0.
        delta=delta0(L.F[0],L.F[2])
        relevant=[f for f,k in facts(delta) if deg(f)[3]]
        assert len(relevant)==1
        target=L.outconn[relevant[0]]
    data.append(collision(L,list(range(L.s)),L.E,(1,2)if j==3 else(0,2),target=target))
    L=T[3]
    t,T1,h,q,d,D=K
    data.append(collision(L,[0,1],Z,(0,2)if j==3 else(1,4),target=q))
    if j==12:
        old=L.D[fkey(ring().gens()[6])]
        data.append(collision(L,[0,1],Z,(2,3),old=old,target=h))
    # Unsplit penultimate fibre.
    x,v=ring().gens()[6],ring().gens()[8]
    D0={fkey(x):t,fkey(1+x):T1,fkey(x-v):h,fkey(x*v+x+v):q,fkey(v):d,fkey(1+v):D}
    L=Stage(D0,(6,8))
    assert L.keys==[fkey(a)for a in(x,x+1,x-v,x*v+x+v)]
    data.append(collision(L,[0,1],N))
    data.append(collision(L,[0,1],N,(2,3),target=W[2]))
    return data

def local(j,T,K):
    # Columns from the triple scaling s=-1+lambda S, a=lambda A, t=lambda u, d=lambda.
    L=T[3];R=intermediate(j,T)
    m=R.nrows()
    if j==3:
        X=lift(T[1].E,Mat([[0],[0],[1]]))
        Y=lift(T[2].E,join(zero(2,1),X,X*Q(7,2)))
        A0=join(Y,zero(6,1),-Y,zero(6,1))
    else:
        P=lift(T[1].E,Mat([[1],[0],[Q(-1,2)],[0]]))
        X=lift(T[2].E,join(zero(6,1),P))
        a,b,c=[rows(eye(3),[i])for i in range(3)]
        A0=join(zero(6,3),X*((4*a+4*b+3*c)/7),4*X*a,4*X*b,3*X*c)
    psi=join(*image(L,eye(L.n),[0,1]))*L.E
    E=lift(columns(psi,pivot(R,m)),A0)
    t,T,h,q,d,D=K
    assert not((t+h+q+d)*E)
    assert stable(E.transpose(),[M.transpose()for M in (t,h,q)]).nrows()==E.ncols()
    return E

def check(j):
    charts=square(j,7)
    Z,C,T=charts[0]
    K,W,P,N=merged(j,7,charts)
    test=atlas(j,T,K,W,N)
    E=local(j,T,K)
    t,T1,h,q,d,D=K
    m=t.nrows()
    assert len(P)==43
    coord=[]
    for (k,u),(A,B,C,F)in sorted(P.items()):
        assert A==B and not (W[2]*(A-C))and not F
        a=N*A
        y0,yT,yh,yq,yend=[rows(a,range(i*m,(i+1)*m))for i in range(5)]
        assert not any([y0,yT,yend,yh+yq])
        assert not(h*yh+8*yh)and not(q*yh+4*yh)
        assert not ((t+h+q+d)*yh)
        if yh:coord.append((k,u,yh))
    H=join(*(x.transpose()for k,u,x in coord))
    assert H.rank()==1 and join(H,E.transpose()).rank()==E.ncols()
    L=basis(H)
    p=pivot(L,1)[0]
    return dict(J=j,rank_before_last_two=m,rank_last=N.ncols(),
                collision_and_exact_ranks=test,local_rank=E.ncols(),alternating_checked=len(P),
                obstruction_rank=H.rank(),direction=list(map(str,L.tolist()[0])),
                nonzero=[[k,u,str(x[p,0])]for k,u,x in coord])
if __name__=='__main__':
    guard(530)
    out=[check(j)for j in (3,12)]
    (results/'v20rfperiods_check.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
    print([(r['J'],r['obstruction_rank'],len(r['nonzero']))for r in out])
