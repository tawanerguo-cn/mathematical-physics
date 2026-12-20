"""Prune period columns which cannot contribute at the remaining weight."""
from functools import lru_cache
from v20last import euler,zero,join,coefficients,Q,iszero
from v20ray import Mat,rows
import sympy as sy

@lru_cache(None)
def moves(N):
    E=euler(N)
    levels=[list(range(E.r))]+[[j for j,w in enumerate(E.w)if w<=N-i]for i in range(1,N+1)]
    thin=[]
    for a,b in zip(levels,levels[1:]):
        T=Mat(len(a),len(b))
        for k,j in enumerate(b):T[a.index(j),k]=1
        thin.append(T)
    A={q:rows(M,levels[len(q)])for q,M in E.actions.items()}
    return E,thin,A

def path(N,F,M,rev=False):
    E,projections,A=moves(N)
    W={i:zero(F.nrows(),F.ncols())for i in M}
    def step(w,S):
        if len(w)==N or not S:return
        T=S*projections[len(w)]
        if not T:return
        for i,g in M.items():
            q=(i,)+w
            a=q[::-1]if rev else q
            if a in A:
                if rev and len(q)%2:W[i]-=T*A[a]
                else:W[i]+=T*A[a]
            if len(q)<N and g:step(q,g*T)
    step((),F)
    H=F+sum((m*W[i] for i,m in M.items()),zero(F.nrows(),E.r))
    return H,W

def period(L,C,Z,N,show=False):
    """Same endpoint formula as v20last.close, with weight-filtered paths."""
    E=euler(N);F=E.lift(C,Z)
    assert len(L.flags)==1
    flag={Q(0):0,**{Q(-c):i+1 for i,c in L.flags[0]}}
    assert len(flag)==L.s==3
    Y=[None]*L.s
    if show:print('thin Euler',N,E.r,L.n,flag,flush=True)
    if set(flag)=={0,1,-1}:
        M={int(a):L.M[i]for a,i in flag.items()}
        G,U=path(N,F,M)
        assert iszero(M[1]*G)
        H,W=path(N,G,{**M,0:-L.right},True)
        for a,i in flag.items():
            Y[i]=U[int(a)]-W[0]+(W[int(a)]if a else zero(L.n,E.r))
    elif set(flag)=={0,-1,-2}:
        H,W=path(N,F,{0:-L.right,1:L.left,-1:L.M[flag[-2]]},True)
        Y[0]=W[1]-W[0];Y[flag[-1]]=-W[0];Y[flag[-2]]=W[-1]-W[0]
    elif set(flag)=={0,-1,Q(-1,2)}:
        H,W=path(N,F,{0:L.left,1:-L.right,-1:L.M[flag[Q(-1,2)]]})
        Y[0]=W[0]-W[1];Y[flag[-1]]=-W[1];Y[flag[Q(-1,2)]]=W[-1]-W[1]
    else:raise NotImplementedError(flag)
    Y[0]+=L.D0*F;u=L.D1*H
    V=join(*[t-u for t in Y],*([L.P1*H]if L.r1 else []))
    assert L.H0*V==L.P0*F
    return E,V

def close(L,C,Z,h,N,show=False):
    E,V=period(L,C,Z,N,show)
    return [sy.expand(t)for t in coefficients(h,V,E,h.nrows()-1)]
