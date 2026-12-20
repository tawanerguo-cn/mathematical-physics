"""Exact alternating Euler sums for both orientations, through b^1."""
import json,time
from itertools import product
from math import factorial
from collections import defaultdict
from functools import lru_cache
import sympy as s
from flint import fmpq_mpoly_ctx as Ring,fmpq as Q
from v20jetmix import read,colors,results
from v20jetmix_boundary import boundary,N,systems,gamma_ratio,mul
from v20jetone_exact import periods,word_numeric
K=Ring.get(('pi','z3','z5','L','p4','p5','p6','g'))
O=K.constant(0);one=K.constant(1)
symbols=(s.pi,s.zeta(3),s.zeta(5),s.log(2),*(s.polylog(j,s.S.Half) for j in (4,5,6)),s.Symbol('G01111M'))
@lru_cache(None)
def encode(x):
    if not x:return O
    return K.from_dict({m:Q(str(c))for m,c in s.Poly(s.expand(x),*symbols).terms()})
def decode(x):
    return s.expand(sum(s.Rational(str(c))*s.prod(q**int(i)for q,i in zip(symbols,m)) for m,c in x.terms()))
def sparse(M):
    return [[(j,Q(str(x)))for j,x in enumerate(row)if x]for row in M.tolist()]
def apply(M,X):
    return [sum((X[j]*c for j,c in row if X[j]),O)for row in M]
def axpy(Y,X,f=1):
    for i,v in enumerate(X):
        if v:Y[i]=Y[i]+v*f
def scale(S,f):
    return [[sum((v[i]*f[k-j]for j,v in enumerate(S[:k+1])),O) for i in range(len(S[0]))] for k in range(N+1)]
def advance(C,A,G,reverse=False):
    # For each i record b*regularized integral of the solution against dlog(x-i).
    m=len(A); d=len(A[0])
    v=[list(y)for y in C]
    R=[[[O]*d for _ in range(N+1)]for _ in range(m)]
    H=[[O]*d for _ in range(N+1)]
    for j in range(N+1):
        if reverse:
            for i in range(m):axpy(v[j],apply(A[i],R[i][j]),-1)
        else:
            H[j]=list(v[j])
            for i in range(m):axpy(H[j],apply(A[i],R[i][j]))
        def dfs(w,x):
            if not any(x):return
            r=j+len(w)+1
            for i in range(m):
                z=G((i,)+w)
                if z:axpy(R[i][r],x,z)
            if r<N:
                for i in range(m):dfs((i,)+w,apply(A[i],x))
        if j<N:dfs((),v[j])
    return (v if reverse else H),R
def transport(opp,G,raw):
    L=systems(opp)[2];A=[sparse(v)for v in L]
    d=L[0].rows
    W=[[O]*d for _ in range(N+1)]
    for rho,R in boundary(opp).items():
        Y=[[encode(v)for v in vec] for vec in R]
        f=[((-rho*K.gen(3))**j)*Q(1,factorial(j))for j in range(N+1)]
        Y=scale(Y,f)
        for U,V in zip(W,Y):axpy(U,V)
    inv0=sparse(L[0].inv())
    @lru_cache(None)
    def F(w):
        return encode((-1)**len(w)*G(tuple(1-i for i in w[::-1])))
    H,X=advance(W,[A[0],A[2],A[1]],F)
    assert not any(any(apply(A[2],x))for x in H)
    # Verify absence of any residue at the spurious t=1/2 letter for each J,color.
    residues=defaultdict(lambda:[O]*(N+1))
    for side,J,c,i,poly in raw:
        if side!=opp or i<2*d or i>=3*d:continue
        for j,v in enumerate(poly):
            if Q(v):
                for k in range(N+1-j):residues[tuple(J),c][j+k]+=H[k][i-2*d]*Q(v)
    assert not any(any(v)for v in residues.values()),residues
    V,Y=advance(H,[A[1],A[2],A[0]],F,True)
    # The 1-endpoint residue has a semisimple zero eigenvalue. Apply the
    # finite part of (L1+delta I)^(-1) and retain its residue for the IBP jet.
    M=L[1]
    U=s.Matrix.hstack(*M.nullspace())
    D=s.Matrix.hstack(*M.T.nullspace()).T
    P=U*(D*U).inv()*D
    inv1=sparse((M+P).inv()-P)
    pi=sparse(P)
    null=[apply(pi,v)for v in V]
    if opp:assert not any(any(v)for v in null)
    pole=defaultdict(lambda:[O]*(N+1))
    for side,J,c,i,poly in raw:
        if side!=opp or i<d or i>=2*d:continue
        for j,v in enumerate(poly):
            if Q(v):
                for k in range(N+1-j):pole[tuple(J),c][j+k]+=null[k][i-d]*Q(v)
    assert not any(any(v)for v in pole.values()),[(k,x)for k,x in pole.items()if any(x)][:2]
    R=[X[0],X[2],X[1]]
    for j in range(N+1):
        axpy(R[0][j],apply(inv0,W[j]))
        axpy(R[1][j],apply(inv1,V[j]),-1)
        for i,l in enumerate([2,0,1]):axpy(R[i][j],Y[l][j],-1)
        # Exact total derivative check.
        test=[O]*d
        for i in range(3):axpy(test,apply(A[i],R[i][j]))
        assert test==null[j],j
    return R+[[[-x for x in v]for v in null]]
def solve():
    start=time.time()
    raw=json.loads((results/'v20jetmix_rows.json').read_text(encoding='utf-8'))
    G=periods(N)
    print('MZVs',time.time()-start,flush=True)
    total=defaultdict(lambda:[O]*(N+1))
    for opp in [True,False]:
        R=transport(opp,G,raw)
        print('transport',opp,time.time()-start,flush=True)
        d=len(R[0][0])
        for side,J,c,i,poly in raw:
            if side!=opp:continue
            r,z=divmod(i,d)
            for j,v in enumerate(poly):
                if Q(v):
                    for k in range(N+1-j):
                        total[tuple(J),c][j+k]+=R[r][k][z]*Q(v)
    pref=mul(gamma_ratio((2,-2,-1),(1,1)),[4 if k%2==0 else 0 for k in range(N+1)])
    by_group={}
    sums={i:[s.S.Zero]*(N+1)for i in range(5)}
    for (J,c),row in sorted(total.items()):
        val=mul([decode(v)for v in row],pref)
        by_group[J,c]=val
        sums[c]=[s.expand(x+y)for x,y in zip(sums[c],val)]
    from mpmath import mp
    mp.dps=67
    numbers={}
    for symbol in set().union(*(x.free_symbols for L in by_group.values()for x in L)):
        assert str(symbol).startswith('G')
        w=tuple(-1 if x=='M'else int(x)for x in str(symbol)[1:])
        val=word_numeric(w,252);assert abs(val-word_numeric(w,218))<mp.mpf('1e-57')
        numbers[symbol]=s.Float(str(val),60)
    def digits(v):return [str(s.N(x.subs(numbers),40))for x in v]
    out=dict(scope='K3q;4 tree I=(7,13) only. b=-epsilon. Includes 8 exp(-3 gamma b)/(h Gamma(h)^3) and both angular normalizations.',records=[(J,len(T))for J,T in read().items()],powers=list(range(-5,N-4)),values={colors[c]:list(map(str,v))for c,v in sums.items()},numeric={colors[c]:digits(v) for c,v in sums.items()},terms=[(J,colors[c],list(map(str,v)),digits(v))for (J,c),v in by_group.items()],constants={str(k):str(v)for k,v in numbers.items()})
    (results/'v20jetmix.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
    print(time.time()-start,out['numeric'],out['constants'],flush=True)
if __name__=='__main__':solve()
