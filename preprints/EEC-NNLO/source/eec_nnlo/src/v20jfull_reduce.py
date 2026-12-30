"""Collect common monomial denominators in at most three remaining variables."""
from v20jfull_compact import *
def basis(K):
    T=Set(K)
    ops=[]
    for i,k in enumerate(T.keys):
        if len(k)<=1:continue
        opt=[]
        try:
            for u,v in k:
                c,e=T.product([(ring().from_dict({u:v}),1)])
                e=list(e);e[i]-=1
                opt.append((c,e))
        except KeyError:continue
        ops.append((i,opt))
    return sorted(ops,key=lambda x:len(x[1]))
def descend(A,i,ops,limit):
    grp=defaultdict(dict)
    for h,y in A.items():grp[h[i]][h]=y
    hi=max(grp);lo=min(grp)
    if hi==lo:return A
    for n in range(hi,lo,-1):
        T=grp[n-1]
        for h,y in grp.pop(n).items():
            if not y:continue
            for c,e in ops:
                v=plus(h,e)
                q=y if c==1 else y*c
                if v in T:T[v]+=q
                else:T[v]=q
        if len(T)>limit:return A
    return {h:y for h,y in grp[lo].items()if not iszero(y)}
