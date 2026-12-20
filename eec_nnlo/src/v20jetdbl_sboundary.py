"""Tangential boundary for the penultimate ray. The q contour enters the upper half-plane."""
from v20jetdbl_y import *
from v20jetind_exact import periods,encode,apply,axpy,O,K as Ring
import sympy as sy
from math import factorial

@lru_cache(None)
def imag(z):
    # The first formal variable stands for i*pi here.
    V=encode(z)
    return Ring.from_dict({m:q*(-1)**(int(m[0])//2)for m,q in V.terms()})
def mat(x):
    return [[(i,q)for i,q in enumerate(row)if q]for row in x.tolist()]

def signed_boundary(L,C,K=6):
    Z=mzv(N)
    V=[[O]*L.n for _ in range(K+1)]
    for i,row in enumerate(C.tolist()):
        for j,q in enumerate(row):
            if q and Z.w[j]<=K:V[Z.w[j]][i]+=imag(Z.basis[j])*q
    G=periods(K)
    @lru_cache(None)
    def W(w):return imag(G(tuple((0,1,-1)[i]for i in w)))
    def empty(n=None):return [[O]*(L.n if n is None else n)for _ in range(K+1)]
    def march(start,M,rev=False):
        p=[list(t)for t in start]
        R=[empty()for _ in M]
        for i in range(K+1):
            if rev:
                for k,T in enumerate(M):axpy(p[i],apply(T,R[k][i]),-1)
            def walk(w,a):
                if not any(a):return
                h=i+len(w)+1
                for j,T in enumerate(M):
                    z=W((j,)+w)
                    if z:axpy(R[j][h],a,z)
                    if h<K and any(T):walk((j,)+w,apply(T,a))
            if i<K:walk((),p[i])
            if not rev:
                for k,T in enumerate(M):axpy(p[i],apply(T,R[k][i]))
        return p,R
    F=V;past={0};A=[empty()for _ in range(L.s)]
    for flags in L.flags:
        pos={i+1 for i,t in flags if t==-1}
        neg={i+1 for i,t in flags if t==1}
        assert len(pos)+len(neg)==len(flags)
        print('matching',pos,neg,flush=True)
        M=[sum((L.M[j]for j in group),zero(L.n))for group in (past,pos,neg)]
        H,X=march(F,list(map(mat,M)))
        if pos:
            Z0=mat(M[1]);jump=empty()
            for j in range(K):
                v=H[j]
                for i in range(1,K-j+1):
                    axpy(jump[j+i],v,Ring.gen(0)**i/Q(factorial(i)))
                    v=apply(Z0,v)
            for j in range(K+1):
                axpy(X[1][j],jump[j]);axpy(H[j],apply(Z0,jump[j]))
        F,Yr=march(H,list(map(mat,[-sum(M,zero(L.n)),*M[1:]])),True)
        for w,group in enumerate((past,pos,neg)):
            for i in group:
                for j in range(K+1):
                    axpy(A[i][j],X[w][j]);axpy(A[i][j],Yr[0][j])
                    if w:axpy(A[i][j],Yr[w][j],-1)
        past=past|pos|neg
    out=[]
    D0,D1,P1,H0,P0=map(mat,[L.D0,L.D1,L.P1,L.H0,L.P0])
    for j in range(K+1):
        axpy(A[0][j],apply(D0,V[j]))
        z=apply(D1,F[j]);t=[]
        for i in range(L.s):
            axpy(A[i][j],z,-1)
            t+=A[i][j]
        if L.r1:t+=apply(P1,F[j])
        assert apply(H0,t)==apply(P0,V[j])
        out.append(t)
    return out

def matrix_save(D):
    with gzip.open(scratch/'v20jetdbl_mats.json.gz','wt',encoding='utf8')as f:
        def packed(M):return [[(j,int(c.p),int(c.q))for j,c in row]for row in mat(M)]
        json.dump([(str(pp(k)),packed(D[k]))for k in sorted(D)],f)
def make():
    X,C,_=ready()
    L=Stage(X.outconn,(1,2))
    V=signed_boundary(L,C)
    with gzip.open(scratch/'v20jetdbl_endpoint.json.gz','wt',encoding='utf8')as f:
        json.dump([[[(list(map(int,m)),int(c.p),int(c.q))for m,c in z.terms()]for z in v]for v in V],f)
    matrix_save(L.connection())
def load1():
    with gzip.open(scratch/'v20jetdbl_p1.json.gz','rt',encoding='utf8')as f:h,M=json.load(f)
    return tuple(h),{(i,j):Y.from_dict({tuple(m):Q(c,d)for m,c,d in w})for i,j,w in M}

if __name__=='__main__':make()
