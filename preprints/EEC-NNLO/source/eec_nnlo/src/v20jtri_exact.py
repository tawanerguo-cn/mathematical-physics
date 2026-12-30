"""Canonical 128-state triangular logarithmic system for FAf D03,D13."""
from v20jtri import *
from v20jetmix_exact import encode,decode,sparse,apply,axpy,advance,O
from v20jetF13_boundary import pseudo
from v20jetpair_exact import mul
from functools import lru_cache
import time
def v_boundary(M):
    g=gamma_ratio((6,2),(8,))
    y=[s.Matrix([1,-s.S.Half])]+[s.zeros(2,1)]*N
    z=[s.Matrix([0,s.Rational(2,3)*q])for q in g]
    a=horizontal(M[0],M[1]+M[2],y,6)
    c=horizontal(M[0],M[1]+M[2],z,4)
    b2=gamma_ratio((1,-1),())
    hard=[];soft=[]
    for x,t,u in zip(a,c,b2):
        y=(x+t).applyfunc(s.expand)
        at1=-(M[1]+M[2]).inv()*M[0]*y
        hard.append(s.Matrix.vstack(y,at1,at1,at1))
        soft.append(s.Matrix([0,0,0,0,u,u/6,u,u/6]))
    return hard,soft
def coeff(P,Q):
    return [sum((s.kronecker_product(P[i],Q[n-i])for i in range(n+1)),s.zeros(P[0].rows*Q[0].rows,1)).applyfunc(s.expand)for n in range(N+1)]
def boundary(V,P,R,A):
    h0,h1=v_boundary(tuple(v[:2,:2]for v in V))
    if V[0].rows==3:
        def embed(Y):return [s.Matrix([v[i//3*2+i%3] if i%3!=2 else (v[i//3*2]-6*v[i//3*2+1])/2 for i in range(12)])for v in Y]
        h0,h1=embed(h0),embed(h1)
    T=[s.Matrix([1,1,1,0])]+[s.zeros(4,1)]*N
    W=[s.Matrix([0,0,0,2*v])for v in gamma_ratio((1,1,-1,-1),(2,-2))]
    D={}
    mat=-R[1].inv()*R[0]
    for rho,H in [(5,h0),(6,h1)]:
        B=horizontal(R[0],R[1],coeff(H,T),1)
        C=horizontal(R[0],R[1],coeff(H,W),2)
        data=[]
        for y,z in zip(B,C):
            t=(y+z).applyfunc(s.expand)
            c=s.Matrix.vstack(t,mat*t,s.zeros(2*R[0].rows,1)).applyfunc(s.expand)
            err=(A[1]*c-rho*c).applyfunc(s.expand)
            assert err.is_zero_matrix,(rho,len(data),[(j,w)for j,w in enumerate(err)if w][:5])
            data.append(c)
        D[rho]=data
    return D
def transport(A,D):
    G=periods(N)
    C=[[encode(v)for v in x+y]for x,y in zip(D[5],D[6])]
    L=[sparse(v)for v in A]
    @lru_cache(None)
    def backward(w):return encode((-1)**len(w)*G(tuple((0,1,-1)[i]for i in w[::-1])))
    H,R=advance(C,L,backward)
    inv0,P0=pseudo(s.ImmutableMatrix(A[0]))
    pi=sparse(P0);i0=sparse(inv0)
    W=s.Matrix.hstack(*A[0].nullspace())
    left=sparse((W.T*W).inv()*W.T*P0)
    residue=[]
    for k in range(N+1):
        check=apply(pi,H[k])
        residue.append(apply(left,H[k]))
        for i in range(3):R[i][k]=[-x for x in R[i][k]]
        axpy(R[0][k],apply(i0,H[k]))
        for rho,rows in D.items():axpy(R[1][k],[encode(v)for v in rows[k]],Q(-1,rho))
        total=[O]*A[0].rows
        for i in range(3):axpy(total,apply(L[i],R[i][k]))
        assert total==[-x for x in check]
    return R+[residue]
def solve():
    tic=time.monotonic()
    V,P,R,A=setup()
    D=boundary(V,P,R,A)
    print('boundary',time.monotonic()-tic,flush=True)
    Z=transport(A,D)
    print('transport',time.monotonic()-tic,flush=True)
    rows=json.loads((results/'v20jtri_rows.json').read_text(encoding='utf8'))
    rows.extend([i,3,j,v]for i,j,v in json.loads((results/'v20jtri_delta.json').read_text(encoding='utf8')))
    groups=contract(Z,rows)
    total=[s.expand(sum(v))for v in zip(*groups.values())]
    out=dict(scope='K3q;4 FAf I=(13,15^k), p=(1,3) only, Born prefactor included.',
       records={str(v[0][-1]):len(v)for v in data().values()},powers=list(range(-5,2)),b=total,
       epsilon=[(-1)**(i+1)*v for i,v in enumerate(total)],by_group_b=groups)
    print(total,flush=True)
    (results/'v20jtri.json').write_text(json.dumps(out,indent=1,default=str)+'\n',encoding='utf8')
def contract(Z,rows):
    sums=defaultdict(lambda:[O]*(N+1))
    for idx,j,l,v in rows:
        for k,z in enumerate(v):
            if not Q(z):continue
            for m in range(N+1-k):sums[idx][m+k]+=Q(z)*Z[j][m][l]
    pref=gamma_ratio((-2,),(1,))
    groups={i:mul([8*v for v in pref],[decode(t)for t in a])for i,a in sums.items()}
    return groups
if __name__=='__main__':solve()
