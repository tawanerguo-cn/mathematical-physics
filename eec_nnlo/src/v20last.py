"""Terminal ray with a removable crossing at t=1."""
from v20lastpath import *
def prepare(k,order,show=False,mode=FractionChart,col=4,raw=None):
    ctx.cap=max(14,ctx.cap)
    N=len(order)+2
    if mode is None:
        D={f:exact(q)for f,q in initial(*k).items()}
        E=Set(D).input(*k,order,col,q=raw)
    else:
        T=mode(*k)
        D,E=T.lean(T.expression(col,raw))
    A=vectors(E,N)
    Z=mzv(N);C=Z.base
    assert N>=Z.N
    for i,j in enumerate(order):
        if not A:return [sy.S.Zero]*(N+1)
        L=Stage(D,order[i:])
        k=Set(D).lookup.get(L.x0)
        drop=k is None or all(u[k]>=0 for u in A)
        if show:print(j,len(A),L.n,L.s,L.r0,L.r1,L.flags,flush=True)
        if i==len(order)-1:break
        D,C=L.advance(C,Z,drop)
        A=forward(A,L,show)
    L.E=eye(L.dim);L.out=zero(L.dim,1)
    L.outconn={f:None for f in D if not deg(f)[j]}
    A=forward(A,L,show)
    h=sum(A.values(),zero(N+1,L.dim))
    n=next(i for i,r in enumerate(h.tolist())if any(r))
    if show:print('last',L.dim,'min power',n,'weight',N-n,flush=True)
    return L,C,Z,h,N-n
jobs=[(((13,15),(4,),(12,14)),(11,0,1,2,4)),
      (((13,15),(3,4),(5,)),(4,11,1,10,2,0))]

from v20jetone_exact import periods
from v20mzv import MZV
from itertools import product
from functools import lru_cache

@lru_cache(None)
def euler(N):
    return Euler(N)
class Euler(MZV):
    def __init__(self,N):
        self.N=N
        self.G=periods(N)
        B={sy.S.One:0}
        T=[]
        for k in range(1,N+1):
            for w in product((0,1,-1),repeat=k):
                v=sy.expand(self.G(w))
                if not v:continue
                for z in sy.Add.make_args(v):
                    c,t=z.as_coeff_Mul()
                    if c:
                        if t in B:assert B[t]==k
                        B[t]=k
                T.append((w,v))
        for k in range(2,N+1):
            for a,i in list(B.items()):
                for b,j in list(B.items()):
                    if i+j==k:B[sy.expand(a*b)]=k
        self.basis=list(B);self.w=list(B.values());self.r=len(B)
        self.actions={w:self.mult(len(w),v)for w,v in T}
    def lift(self,C,Z):
        A=zero(C.ncols(),self.r)
        for j,k in enumerate(Z.w):
            if k<=self.N:A[j,self.basis.index(Z.basis[j])]=1
        return C*A
    def path(self,F,M,rev=False):
        R={j:zero(F.nrows(),F.ncols())for j in M}
        def proc(S,w):
            for j in M:
                q=(j,)+w
                a=q[::-1] if rev else q
                if a in self.actions:
                    V=S*self.actions[a]
                    if rev and len(q)%2:R[j]-=V
                    else:R[j]+=V
                if len(q)<self.N:proc(M[j]*S,q)
        if self.N:proc(F,())
        return F+sum((A*R[i]for i,A in M.items()),zero(F.nrows(),F.ncols())),R

def close(L,C,Z,h,N=None,show=False):
    """h[k,:] are rational coefficients at b^k, in uncompressed last-ray coordinates."""
    K=h.nrows()-1
    n=next((i for i,r in enumerate(h.tolist())if any(r)),K+1)
    if n>K:return [sy.S.Zero]*(K+1)
    if N is None:N=K-n
    assert N>=K-n and N<=Z.N
    assert len(L.flags)==1
    flag={Q(0):0,**{Q(-c):i+1 for i,c in L.flags[0]}}
    assert len(flag)==L.s==3,flag
    E=euler(N)
    F=E.lift(C,Z)
    Y=[None]*L.s
    if show:print('Euler',N,E.r,flag,flush=True)
    if set(flag)=={0,1,-1}:
        M={int(a):L.M[i] for a,i in flag.items()}
        G,U=E.path(F,M)
        # The entire incoming period is analytic at this apparent singularity.
        assert iszero(M[1]*G),'nonremovable logarithm on the ray'
        H,W=E.path(G,{**M,0:-L.right},True)
        for a,i in flag.items():
            Y[i]=U[int(a)]-W[0]+(W[int(a)]if a else zero(L.n,E.r))
    elif set(flag)=={0,-1,-2}:
        H,W=E.path(F,{0:-L.right,1:L.left,-1:L.M[flag[-2]]},True)
        Y[0]=W[1]-W[0];Y[flag[-1]]=-W[0];Y[flag[-2]]=W[-1]-W[0]
    elif set(flag)=={0,-1,Q(-1,2)}:
        q=flag[Q(-1,2)]
        H,W=E.path(F,{0:L.left,1:-L.right,-1:L.M[q]})
        Y[0]=W[0]-W[1];Y[flag[-1]]=-W[1];Y[q]=W[-1]-W[1]
    else:raise NotImplementedError(flag)
    Y[0]+=L.D0*F
    u=L.D1*H
    V=join(*[t-u for t in Y],*([L.P1*H]if L.r1 else []))
    assert L.H0*V==L.P0*F
    return [sy.expand(t)for t in coefficients(h,V,E,K)]

def solve(k,order,show=False):
    L,C,Z,h,m=prepare(k,order,show)
    v=close(L,C,Z,h,m,show)
    d=normalise(v,len(order))
    raw=cases(4)[k]
    return dict(I=k[0],edges=k[1],J=k[2],count=len(raw),id=raw[0][-1],order=order,
                b={str(i):str(u)for i,u in d.items()if u})
if __name__=='__main__':
    rows=[]
    for k,t in jobs:
        r=solve(k,t,True)
        print(r,flush=True)
        rows.append(r)
        (results/'v20jaf_last.json').write_text(json.dumps(dict(rows=rows,total=sumrows(rows),
                    complete=len(rows)==len(jobs),powers=list(range(-5,2))),indent=2)+'\n',encoding='utf8')
