"""Linear reducibility tests after changing the dimensionless energy variables."""
from v20cycle_axis import *
from functools import lru_cache
def pullback(F,j,A,B):
    g=ring().gens()
    polys=[A,B]
    for f in F:
        n=deg(f)[j]
        if not n:
            polys.append(pp(f))
            continue
        u=ring().constant(0)
        for t,z in f:
            e=list(t);r=e[j];e[j]=0
            u+=ring().from_dict({tuple(e):z})*A**r*B**(n-r)
        polys.append(u)
    return getset(polys)
def core():
    K=getset(polynew())
    for j in [2,6,4,8]:K=reduce1(K,j)
    return K
def goal(K,m=(0,3,7)):
    if any(any(c<0 for u,c in f)for f in K):return []
    def rec(D,M,T):
        if not M:return [T]
        out=[]
        for j in M:
            if any(deg(f)[j]>1 for f in D):continue
            A=tuple(split(f,j)for f in D if deg(f)[j])
            if len(A)>8:continue
            R=reduce1(D,j)
            if len(M)==1:
                if not all(c in (1,2,-1,Q(1,2))for a in flags(A,[])for i,c in a):continue
                if len(A)>2:continue
                out.append(T+(j,));continue
            for B in rec(R,M-{j},T+(j,)):
                if all(c==1 for a in flags(A,B[len(T)+1:])for i,c in a):
                    out.append(B)
        return out
    return rec(K,set(m),())
def changes(F,m=(0,3,7)):
    g=ring().gens()
    for i in m:
        which=[j for j in m if j!=i]
        opts=[ring().constant(1)]+[q for j in which for q in (g[j],g[j]+1)]
        opts += [pp(f)for f in F if deg(f)[i]==0 and pp(f)not in opts]
        for a in opts:
            for b in opts:
                if a==b:continue
                yield i,g[i]*a,b
def find(K):
    n=0
    for j,p,q in changes(K):
        L=pullback(K,j,p,q)
        n+=1
        ok=goal(L)
        if ok:print('success',j,p,q,ok,flush=True)
    print('steps',n)
if __name__=='__main__':find(core())
