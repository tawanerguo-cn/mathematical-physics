"""One external pole. q=1 boundary, Fuchsian transport and coefficients."""
import sympy as s
from flint import fmpq_mat as Mat,fmpq as Q
from v20jettwin_conn import push
from v20jettwin_beam import systems,order
from v20jettwin_exact import periods,expgen,mult,kernel,boundary,action
from v20input import results
from time import perf_counter
from collections import defaultdict
import json

def xtop(t,G,N):
    # z=x/(1+x) at q=r=1. T=b int s^(7b) (1-s)^b/(s-1-x) ds.
    a=3+t
    A=s.Matrix([[a,0],[1,a+1]]);B=s.diag(a,a-8)
    K=expgen(lambda j:(-7)**j+(-1)**j-(-8)**j,N)
    U=expgen(lambda j:(-1)**j+1,N)
    C=[s.Matrix([k,u-k])for k,u in zip(K,U)]
    J0=[A.inv()*v for v in C]
    for n,l,M in kernel([B,A,s.zeros(2)],G,N):
        if l==1:
            for j in range(N+1-n):J0[n+j]-=M*C[j]
    J1=[-B.inv()*A*v for v in J0]
    return [s.Matrix.vstack(x-y,-y,-y).applyfunc(s.expand)for x,y in zip(J0,J1)]

def rtop(t,G,N):
    a=3+t
    C=xtop(t,G,N)
    X=(s.Matrix([[a,0],[1,a+1]]),-a*s.eye(2),s.Matrix([[-a,0],[-1,7-a]]))
    R=push(X,[s.diag(2,-6),(1+t)*s.eye(2)],{(0,1):(1,(0,0)),(0,2):(1,(1,0)),(1,2):(1,(0,1))})
    for v in C:assert (R[1]*v-(1+t)*v).applyfunc(s.expand)==s.zeros(6,1)
    J1=[-v/(1+t)for v in C]
    for n,l,M in kernel(R+[s.zeros(6)],G,N):
        if l==1:
            for j in range(N+1-n):J1[n+j]+=M*C[j]
    J0=[-R[0].inv()*R[1]*v for v in J1]
    V=s.Matrix([1,0,1]if t==0 else [0,1,0])
    U=expgen(lambda j:t*((-1)**j+1),N)
    vec=[]
    for u,v in zip(J0,J1):
        Z=[w[j:j+2,0]for w in (u,v)for j in (0,2,4,4,2)]
        Z.extend([v[2:4,0]-v[4:,0],v[4:,0]-v[2:4,0]])
        blocks=[s.kronecker_product(s.Matrix([a,9*a/7,b,3*b]),V)for a,b in Z]
        vec.append(s.Matrix.vstack(*blocks))
    return [sum((vec[i]*U[j-i]for i in range(j+1)),s.zeros(144,1)).applyfunc(s.expand)for j in range(N+1)]

def start(N,G):
    A=systems()[-1]
    C={}
    norm=expgen(lambda j:2*(-4)**j-(-8)**j+(-1)**j+7**j-2*3**j,N)
    for t in (0,1):
        C[t-2]=rtop(t,G,N)
        B=boundary(t,N,G)
        V=[]
        for j in range(N+1):
            Y=sum((B[i]*norm[j-i]for i in range(j+1)),s.zeros(36,1))
            Z=s.Matrix([0,s.Rational(-9,7),0,0])
            V.append(s.Matrix.vstack(*(s.kronecker_product(Z,Y[i:i+3,0])for i in range(0,36,3))).applyfunc(s.expand))
        C[5+t]=V
    for rho,T in C.items():
        for n,v in enumerate(T):
            check=(A[1]*v-rho*v).applyfunc(s.expand)
            assert check==s.zeros(144,1),(rho,n,check)
    return C

def flint(m):
    return Mat([[Q(str(x)) for x in row]for row in m.tolist()])
def symbolic(m):
    return s.Matrix([[s.Rational(str(x))for x in row]for row in m.tolist()])
def projector(A):
    # Spectral projection to the generalized zero eigenspace. Physical
    # exponents at q=0 are strictly positive; that block has no endpoint term.
    X=flint(A);I=flint(s.eye(A.rows));P=I
    ev=A.eigenvals()
    for k in ev:
        if k:P=P*(I-X/Q(int(k)))
    for j in range(8):
        if P*P==P:break
        P=P*P*(I*3-P*2)
    assert P*P==P
    inv=(X+P).inv()*(I-P)
    return symbolic(P),symbolic(inv)

def transport(G,N):
    A=systems()[-1];V=start(N,G)
    C=[sum((z[i]for z in V.values()),s.zeros(144,1)).applyfunc(s.expand)for i in range(N+1)]
    P=[[s.zeros(144,1)for _ in range(N+1)]for _ in range(3)]
    P[1]=[-sum((z[i]/rho for rho,z in V.items()),s.zeros(144,1))for i in range(N+1)]
    for j,n,v in action(A,C,G,N):P[j][n]+=v
    S,inv=projector(A[0])
    for n in range(N+1):
        for j in range(3):P[j][n]=P[j][n].applyfunc(s.expand)
        rhs=-A[1]*P[1][n]-A[2]*P[2][n]
        P[0][n]=(S*P[0][n]+inv*rhs).applyfunc(s.expand)
        err=(A[0]*P[0][n]-rhs).applyfunc(s.expand)
        assert err==s.zeros(144,1),(n,err)
    return P

def solve(index=106):
    tic=perf_counter()
    D=json.loads((results/f'v20jettwin_{index}_rows.json').read_text(encoding='utf-8'))
    N=D['cap']-1;G=periods(N);print('periods',round(perf_counter()-tic,2),flush=True)
    R=transport(G,N)
    print('transport',round(perf_counter()-tic,2),flush=True)
    P=expgen(lambda j:-(-1)**j-(-2)**j,N)
    for a in (1,2):P=mult(P,[(-a)**j for j in range(N+1)])
    P=[8*t for t in P]
    T=defaultdict(lambda:[s.S.Zero]*(N+1))
    for c,k,l,poly in D['rows']:
        for i,p in enumerate(map(s.Rational,poly)):
            if p:
                for j in range(N+1-i):T[c][j+i]+=p*R[k][j][l]
    b={c:mult(P,v)for c,v in T.items()}
    num={c:[str(s.N(x,32))for x in v]for c,v in b.items()}
    for c,v in b.items():print(c,v,num[c],flush=True)
    out=dict(scope='K3q;4 crossed three-particle denominators, includes the global normalization.',
             index=index,I=[13,14],J=[13],colors=['FFF','FFA','FAA','FFf','FAf'],powers=list(range(-5,N-4)),b=b,b_numbers=num,
             epsilon={c:[(-1)**(j+1)*w for j,w in enumerate(v)]for c,v in b.items()})
    (results/f'v20jettwin_{index}_answer.json').write_text(json.dumps(out,indent=1,default=str)+'\n',encoding='utf-8')
if __name__=='__main__':solve()
