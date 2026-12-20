"""One-dimensional transfer fractions and exactly separable Beta factors."""
from collections import defaultdict
from functools import lru_cache
from math import factorial
from flint import fmpq_series as Rat, fmpq_mat as Mat
from v20tree import ring,Set,pp,fkey
from v20jseven_path import paths
from v20jthirteen_fast import compact2
from v20kq import expgen
@lru_cache(None)
def rising(n,h):
    """Gamma(n+h b)/Gamma(1+h b) times b if n<=0."""
    if n>=1:
        a=Rat([1])
        for i in range(1,n):a*=Rat([i,h])
        return a
    assert h
    a=Rat([h])
    for i in range(n,0):a*=Rat([i,h])
    return 1/a
@lru_cache(None)
def beta(m,n,h,g):
    """b B(m+h b,n+g b) after stripping its universal Gamma quotient."""
    k=1-int(m<=0)-int(n<=0)+int(m+n<=0)
    assert k>=0
    if n+m<=0 and g+h==0:return Rat()
    return Rat([0]*k+[1])*rising(m,h)*rising(n,g)/rising(m+n,g+h)
def quotient(h,g,N):
    return expgen(lambda j:(-h)**j+(-g)**j-(-h-g)**j,N)
def pair(D,Y,a,b):
    """Collapse a plus b if every non-monomial only uses the sum."""
    R=Set(D);U=ring().gens()
    A=R.lookup.get(fkey(U[a]));B=R.lookup.get(fkey(U[b]))
    if A is None or B is None:return
    h,g=[int(D[R.keys[i]][0,0])for i in (A,B)]
    if not (h or g):return
    G={};trans={}
    for i,f in enumerate(R.keys):
        if i in (A,B):continue
        P=pp(f)
        if P.derivative(a)!=P.derivative(b):return
        k=fkey(P.subs({str(U[b]):0}));trans[i]=k
        G[k]=G.get(k,Mat(1,1))+D[f]
    k=fkey(U[a]);G[k]=G.get(k,Mat(1,1))+Mat([[h+g]])
    S=Set(G);t=S.lookup[k];lift=[(i,S.lookup[u])for i,u in trans.items()]
    V={}
    for c,E in Y.items():
        Z=defaultdict(Rat)
        for e,w in E.items():
            m,n=e[A]+1,e[B]+1
            if (m<=0 and not h)or(n<=0 and not g):return
            v=[0]*S.n
            v[t]=m+n-1
            for i,j in lift:v[j]+=e[i]
            Z[tuple(v)]+=w*beta(m,n,h,g)
        V[c]={e:w for e,w in Z.items()if w}
    return G,V,(h,g)
def unary(D,Y,j):
    """A variable t occurs only as t,1+t. Integrate on [0,infinity)."""
    R=Set(D);t=ring().gens()[j]
    A=R.lookup.get(fkey(t));B=R.lookup.get(fkey(1+t))
    if A is None or B is None:return
    h,g=[int(D[R.keys[i]][0,0])for i in (A,B)]
    if not (h or g):return
    keep=[i for i in range(R.n)if i not in(A,B)]
    if any(pp(R.keys[i]).derivative(j)for i in keep):return
    G={R.keys[i]:D[R.keys[i]]for i in keep}
    V={}
    for c,E in Y.items():
        Z=defaultdict(Rat)
        for e,w in E.items():
            m=e[A]+1;n=-m-e[B]
            if (m<=0 and not h)or(n<=0 and not (h+g)):return
            Z[tuple(e[i]for i in keep)]+=w*beta(m,n,h,-h-g)
        V[c]={e:w for e,w in Z.items()if w}
    return G,V,(h,-h-g)
def reduce(D,Y,vars):
    V=tuple(vars);Q=[];ops=[]
    while True:
        ok=False
        for b in reversed(V):
            if b==4:continue
            vals=unary(D,Y,b) if b>3 else None
            if vals:act=(b,)
            else:
                for a in V:
                    if a>=4 or a>=b:continue
                    vals=pair(D,Y,a,b)
                    if vals:act=(a,b);break
            if not vals:continue
            D,Y,q=vals
            V=tuple(j for j in V if j!=b)
            Q.append(q);ops.append(act)
            ok=True
            break
        if not ok:break
    return D,Y,V,Q,ops

