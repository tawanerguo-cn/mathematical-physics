"""Exact logarithmic integration of the recoil-pair system for J empty."""
from collections import defaultdict
from itertools import product
from functools import lru_cache
from time import perf_counter
import json
import sympy as s
from flint import fmpq_mat as Mat,fmpq as Q
from v20jettwin_conn import systems,push
from v20jetone_exact import periods,expgen,mult,kernel
from v20input import results

def initial(t):
    a=3+t
    R=[s.Matrix([[i]])for i in (a,-a,-a)]
    Y=[s.Matrix([[2]]),s.Matrix([[1+t]])]
    A=push(R,Y,{(0,1):(1,(0,0)),(0,2):(1,(1,0)),(1,2):(1,(0,1))})
    return A,s.Matrix([2,1,1])/a

def boundary(t,N,G):
    # At q=1, Q' -> 1; t selects the two branches 1 and (1-Q')^b.
    A,v=initial(t);a=3+t
    assert A[1]*v==(1+t)*v
    R=[-v/(1+t)]+[s.zeros(3,1)for _ in range(N)]
    for n,i,K in kernel(A+[s.zeros(3)],G,N):
        if i==1:R[n]+=K*v
    P=-A[0].inv()*A[1]
    V=s.Matrix([1,0,1]if t==0 else [0,1,0])
    C=[]
    for k in range(N+1):
        x=R[k];y=P*x
        w=s.Matrix([u[j]for u in (y,x)for j in (0,1,2,2,1)]+[x[1]-x[2],x[2]-x[1]])
        C.append(s.kronecker_product(w,V))
    # Gamma(1+a b)^2/Gamma(1+2a b) and optional Gamma(1+b)Gamma(1-b).
    W=expgen(lambda j:2*(-a)**j-(-2*a)**j+t*((-1)**j+1),N)
    return [sum((C[i]*W[k-i]for i in range(k+1)),s.zeros(36,1)).applyfunc(s.expand)for k in range(N+1)]

def start(N,G):
    V=systems()[-1]
    branches={}
    for t in (0,1):
        D=boundary(t,N,G)
        for v in (0,1):
            E=expgen((lambda j:(-1)**j+(-7)**j-2*(-4)**j)if not v else
                      (lambda j:(-1)**j+7**j-2*3**j),N)
            Z=s.Matrix([1,s.Rational(9,7)]if not v else [0,s.Rational(-9,7)])
            rho=t-2+7*v
            C=[]
            for k in range(N+1):
                a=sum((D[i]*E[k-i]for i in range(k+1)),s.zeros(36,1))
                w=s.kronecker_product(Z,a).applyfunc(s.expand)
                check=(V[1]*w-rho*w).applyfunc(s.expand)
                assert check==s.zeros(72,1),(t,v,k,check)
                C.append(w)
            branches[rho]=C
    return branches

def action(A,V,G,N):
    # Transport from q=1 down to q=0, then form the moments at q=0,1,-1.
    mats=[Mat([[int(x)for x in row] for row in m.tolist()])for m in A]
    d=A[0].rows
    for i,v in enumerate(V):
        if i>=N:break
        R=defaultdict(lambda:Mat(d,1))
        for j,x in enumerate(v):
            for t in s.Add.make_args(x):
                c,z=t.as_coeff_Mul()
                if c:R[z][j,0]=Q(str(c))
        for n in range(N-i):
            out=[defaultdict(lambda:Mat(d,1))for _ in range(3)]
            for w in product(range(3),repeat=n):
                for z,v0 in R.items():
                    u=v0
                    for a in reversed(w):u=mats[a]*u
                    if not u:continue
                    for k in range(3):
                        p=G(tuple((0,1,-1)[j]for j in w[::-1]+(k,)))
                        if not p:continue
                        for term in s.Add.make_args(p):
                            c,q=term.as_coeff_Mul()
                            out[k][z*q]+=u*Q(str((-1)**n*c))
            for k,T in enumerate(out):
                if T:
                    R0=sum((s.Matrix([s.Rational(str(u[j,0]))for j in range(d)])*z for z,u in T.items()),s.zeros(d,1))
                    yield k,n+1+i,R0

def transport(G,N):
    X,R,B,A=systems()
    V=start(N,G)
    C=[sum((z[i] for z in V.values()),s.zeros(72,1)).applyfunc(s.expand)for i in range(N+1)]
    P=[[s.zeros(72,1)for _ in range(N+1)]for _ in range(3)]
    P[1]=[-sum((z[i]/rho for rho,z in V.items()),s.zeros(72,1))for i in range(N+1)]
    for j,n,v in action(A,C,G,N):P[j][n]+=v
    from v20jettwin_106exact import projector
    S,inv=projector(A[0])
    for n in range(N+1):
        # At q=0 the derivative Gauss component is O(q), with no endpoint
        # term. The other component follows from the total derivative.
        for j in range(3):P[j][n]=P[j][n].applyfunc(s.expand)
        rhs=-A[1]*P[1][n]-A[2]*P[2][n]
        P[0][n]=(S*P[0][n]+inv*rhs).applyfunc(s.expand)
        err=(A[0]*P[0][n]-rhs).applyfunc(s.expand)
        assert err==s.zeros(72,1),(n,err)
    return P

def solve(index=105):
    tic=perf_counter()
    D=json.loads((results/f'v20jettwin_{index}_rows.json').read_text(encoding='utf-8'))
    N=D['cap']-1;G=periods(N);R=transport(G,N)
    print('transport',round(perf_counter()-tic,2),flush=True)
    P=expgen(lambda j:2*(-4)**j-(-1)**j-(-2)**j-(-8)**j,N)
    for a in (1,2,8):P=mult(P,[(-a)**j for j in range(N+1)])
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
             index=index,I=[13,14],J=[],colors=['FFF','FFA','FAA'],powers=list(range(-4,N-3)),b=b,b_numbers=num,
             epsilon={c:[(-1)**j*w for j,w in enumerate(v)]for c,v in b.items()})
    (results/f'v20jettwin_{index}_answer.json').write_text(json.dumps(out,indent=1,default=str)+'\n',encoding='utf-8')
if __name__=='__main__':solve()
