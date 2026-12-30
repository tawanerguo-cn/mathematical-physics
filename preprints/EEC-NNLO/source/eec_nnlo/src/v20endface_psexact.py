"""Alternating Euler-sum transport for qQ,gQ mixed detector pairs."""
from v20endface_pssys import *
from v20endface_primary import ROOT
from v20jetone_exact import periods
from v20jetmix_exact import encode,decode,apply,axpy,sparse,O
from itertools import product
from v20end_barnes import evaluate
from v20endface_ss import trunc
from functools import lru_cache
import json
import time

def boundary(g,G,N):
    _,U,W=systems(g)
    b=s.Matrix([-1,0,0,0,(0 if g else -1),0,1,0])
    z=s.Matrix([0,0,0,0,1,0,0,0])
    proj= -U[1].inv()*U[0] if not g else -5*s.eye(8)
    out={}
    for slope,a in ([(-6,b)] if g else [(-6,b),(-7,z)]):
        assert U[0]*a==-5*a
        # Regularized integral against dn/n plus its analytic correction.
        C=[-a/5]
        for r in range(1,N+1):
            c=s.zeros(8,1)
            for w in product((0,1),repeat=r-1):
                t=a
                for i in reversed(w):t=U[i]*t
                c+=t*G((0,)+w)
            C.append(c)
        if slope==-7:
            p=evaluate([(1,[1-e,1+e],[])],N)
            C=[sum((C[k-i]*p.coeff(e,i) for i in range(k+1)),s.zeros(8,1))for k in range(N+1)]
        tmp=[]
        for val in C:
            v=s.Matrix([*val,*(proj*val),*([0]*16)])
            v=s.kronecker_product(v,s.Matrix([1,0])).applyfunc(s.expand)
            assert (W[1]*v-slope*v).applyfunc(s.expand)==s.zeros(64,1)
            tmp.append(v)
        out[slope]=tmp
    return out

def inverse(M):
    d=M.rows
    A=Mat([[int(q) for q in row]for row in M.tolist()])
    assert A.rank()==(A*A).rank()
    I=Mat([[int(a==b)for b in range(d)]for a in range(d)])
    p=A.charpoly().coeffs()[d-A.rank():]
    T=p[-1]*I
    for q in p[-2::-1]:T=T*A+q*I
    P=T/p[0]
    B=(A+P).inv()-P
    assert B*A==I-P
    def S(a):return [[(i,a[j,i])for i in range(d)if a[j,i]]for j in range(d)]
    return S(B),S(P)

def transport(g,G,N):
    W=systems(g)[2]
    A=[sparse(t)for t in W]
    inv,proj=inverse(W[0])
    d=W[0].rows
    def empty():return [[O]*d for _ in range(N+1)]
    L=boundary(g,G,N)
    R=[empty()for _ in range(4)]
    H=empty()
    for slope,U in L.items():
        for k,v in enumerate(U):
            z=[encode(t)for t in v]
            axpy(H[k],z)
            axpy(R[1][k],z,Q(-1,slope))
    @lru_cache(None)
    def rev(word):return encode((-1)**(len(word)-1)*G(tuple((0,1,-1)[i] for i in word[::-1])))
    for k,v in enumerate(H):
        def dfs(w,f):
            r=k+len(w)+1
            if r>N or not any(f):return
            for i in range(3):
                z=rev((i,)+w)
                if z:axpy(R[i][r],f,z)
                if r<N:dfs((i,)+w,apply(A[i],f))
        dfs((),v)
    # Recover the regularized solution at d=0. R1 already contains the
    # correction at d=1, so start with the total derivative itself.
    for k in range(N+1):
        z=[O]*d
        for i in range(3):axpy(z,apply(A[i],R[i][k]),-1)
        axpy(R[0][k],apply(inv,z))
        R[3][k]=apply(proj,z)
    return R

def solve():
    raw=json.loads((ROOT/'results/v20endface_psreduce.json').read_text(encoding='utf-8'))
    assert len(raw)>200
    n=min(i for g,s0,j,v in raw for i,w in enumerate(v) if Q(w))
    N=7-n
    G=periods(N)
    print('min',n,'N',N,flush=True)
    pref=evaluate([(1,[1+2*e,1-4*e],[1-5*e])],N)
    ans={}
    for g in [False,True]:
        R=transport(g,G,N)
        total=[[O]*(N+1) for _ in range(3)]
        for goal,s0,j,v in raw:
            if goal!=g:continue
            b,j=divmod(j,128)
            slope,i=divmod(j,64)
            if (s0 or slope) and b:continue
            for l,coeff in enumerate(v):
                if not Q(coeff):continue
                for k in range(8-l):
                    p=l+k-n
                    if s0 and not slope:total[1][p]+=R[3][k][i]*Q(coeff)
                    if not s0:
                        total[0][p]+=R[3 if slope else b][k][i]*Q(coeff)
                        if not b and not slope:total[2][p]+=R[3][k][i]*Q(coeff)
        r=[trunc(sum(decode(x)*e**(k+n-6) for k,x in enumerate(v))*pref,-6,1)for v in total]
        print(g,'regular',r[0],'radial',r[1],'residue',r[2],flush=True)
        assert not r[2]
        ans['GS' if g else 'PS']={'k_positive':r[0],'k_zero':r[1],'value':s.expand(r[0]+r[1])}
    (ROOT/'results/v20endface_psexact.json').write_text(json.dumps(ans,indent=2,default=str)+'\n',encoding='utf-8')

if __name__=='__main__':solve()
