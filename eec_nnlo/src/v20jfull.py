"""Four-line jet: exact classification and independent gaussian-Schwinger representation."""
from v20star import Star,Geometry,sectors,ctx,Q
from v20treecalc import *
from v20jetsch import partition,fall,gamma,Poly
from v20lastpath import search0
from v20raycalc import run_case
from v20last import close
from itertools import permutations,product
from collections import defaultdict,Counter
from math import prod,factorial
from functools import lru_cache

def det(a):
    if len(a)==1:return a[0][0]
    return sum((-1)**i*u*det([r[:i]+r[i+1:] for r in a[1:]])for i,u in enumerate(a[0])if u)
@lru_cache(None)
def pair():
    g=ring().gens()
    H=[[g[i]if i==j else ring().constant(0)for j in range(4)]for i in range(4)]
    for v,(i,j)in zip(g[7:],ang):
        H[i][i]+=v;H[j][j]+=v;H[i][j]-=v;H[j][i]-=v
    F=det(H)
    Q=[[int(i==j or (j==0 and i==1)) for j in (0,2,3)]for i in range(4)]
    T=[[sum(Q[i][a]*H[i][j]*Q[j][b]for i in range(4)for j in range(4))
             for b in range(3)]for a in range(3)]
    return det(T),F
def mats(p,Q=()):
    g=ring().gens()
    subs={7+i:0 for i in range(5)if i not in p}
    def fun(P):
        for i in Q:P=P.derivative(7+i)
        return P.subs(subs)
    return tuple(map(fun,pair()))
def chart(p,J):
    U,F=mats(p)
    g=ring().gens()
    S=sum(g[:4]);H={}
    for f,n in ((U,-3),(F,2),(S,-7),*[(v,2)for v in g[:4]]):
        expand(H,f,identity(1),n)
    for j in J:expand(H,sum(g[i]for i in range(4)if j>>i&1),sparse(1))
    for i in p:expand(H,g[7+i],sparse(1))
    return {s:exact(v)for s,v in H.items()}
def path0(p,J):
    D=chart(p,J)
    v=tuple([0,1,2,3]+[7+i for i in p])
    R=firsts(frozenset(k for k in D if len(k)>1),v)
    return R
if __name__=='__main__':
    for p in ((0,2),(0,1,2),(1,2,4),(0,1,2,3),(1,2),(3,4)):
        for J in ((),(5,),(7,),(3,)):
            a=path0(p,J)
            print(p,J,a[:1],flush=True)

@lru_cache(None)
def derivatives(p,D,n):
    L=tuple(i for i,t in enumerate(D)for _ in range(t))
    A=n-sum(D);d=A-3
    R=defaultdict(lambda:ring().constant(0))
    for blocks in partition(L):
        for kinds in product((0,1),repeat=len(blocks)):
            f=sum(kinds);u=len(kinds)-f
            P=prod((mats(p,t)[s]for t,s in zip(blocks,kinds)),start=ring().constant(1))
            if P:R[u,f]+=P
    return [(d-u,-1-d-f,P,(-1)**len(L)*fall(Poly([d,-3]),u)*fall(Poly([-1-d,2]),f)*gamma(A))
            for (u,f),P in R.items()]
def angular(I,p,J,data):
    g=ring().gens();U,F=mats(p);S=sum(g[:4]);n=len(I)
    H=chart(p,J);K=Set(H)
    fixed=[(S,-4-n),*[(sum(g[i]for i in range(4)if w>>i&1),-1)for w in J]]
    axes={i:K.lookup[fkey(g[i])]for i in [*range(4),*[7+i for i in p]]}
    vec=defaultdict(Poly);cache={}
    for j,x,D,q,idx in data:
        assert sum(x)==2*n-5+len(J)
        for a,b,P,r in derivatives(p,D,n):
            if (a,b)not in cache:cache[a,b]=K.product([*fixed,(U,a),(F,b)])
            y,h=cache[a,b]
            w=list(h)
            for i,u in enumerate(x):w[axes[i]]+=u+1+(i<2)
            for i in p:
                t=-1-D[i];w[axes[i+7]]+=t
                y/=factorial(t)
            for e,c in P.terms():
                v=w.copy()
                for i in axes:v[axes[i]]+=int(e[i])
                vec[tuple(v)]+=Poly([0]*j+[q*c*y])*r
    return H,{v:m for v,m in vec.items()if m}

def push(D,E,order,show=False,last=True,compact=False,face=None):
    d=len(order)+(face is not None);N=d+2;Z=mzv(min(8,N))
    if face is None:C=Z.base;A=vectors(E,N)
    else:
        C=join(Z.base,zero(1,Z.r))
        A={k:Mat([[p[i]if j==face else 0 for j in range(2)]for i in range(N+1)])for k,p in E.items()}
    if compact:
        from v20jfull_compact import compact as unify
        A=unify(A,D,show)
    st=time.monotonic()
    for i,j in enumerate(order):
        if not A:return {}
        L=Stage(D,order[i:])
        k=Set(D).lookup.get(L.x0)
        drop=k is None or all(u[k]>=0 for u in A)
        if show:print('stage',j,L.n,len(A),L.s,drop,round(time.monotonic()-st,3),flush=True)
        if i+1==d and last and any(c!=1 for u in L.flags for k,c in u):
            L.E=eye(L.dim);L.out=zero(L.dim,1)
            L.outconn={f:None for f in D if not deg(f)[j]}
            A=forward(A,L,show)
            h=sum(A.values(),zero(N+1,L.dim))
            q=next((t for t,row in enumerate(h.tolist())if any(row)),N+1)
            if q>N:return {}
            if show:print('last',L.dim,N-q,L.flags,flush=True)
            V=close(L,C,Z,h,N-q,show)
            break
        D,C=L.advance(C,Z,drop)
        if compact and i+2==d-(face is not None) and len(A)>45:
            from v20jfull_late import reduced
            A=reduced(A,L,show)
        else:A=forward(A,L,show)
        if compact and len(A)>80:A=unify(A,D,show)
    else:
        for k in A:
            for u,f in zip(k,Set(D).keys):
                if u:assert len(f)==1,(u,pp(f))
        v=sum(A.values(),zero(N+1,C.nrows()))
        assert all(not a for row in v.tolist()[:N-Z.N]for a in row)
        V=coefficients(v,C,Z,N)
    return {str(j):str(sy.expand(q))for j,q in normalise(V,d).items()if sy.expand(q)}
def calc(key,c=0,show=False,order=None,compact=False):
    I,p,J=key
    D,E=angular(I,p,J,cases(c)[key])
    if order is None:
        V=search0(D,tuple([0,1,2,3]+[7+i for i in p]))
        order=next(t[-2]for t in V if not t[0])
    return push(D,E,order,show,compact=compact)
