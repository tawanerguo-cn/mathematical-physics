"""Small linear-identity reductions of rational ray coefficients."""
from v20rayform import *
def factorops(K):
    T=Set(K)
    M=ring().gens()
    for j,f in enumerate(T.keys):
        if len(f)<2:continue
        P=pp(f)
        for u,v in f:
            p=ring().from_dict({u:v})
            try:
                a=T.product([(p,1)])
                b=T.product([(P-p,1)])
            except KeyError:continue
            yield j,a,b
            break
def compact(A,K,show=False):
    n0=len(A)
    if n0<45:return A
    for i,a,b in factorops(K):
        group=defaultdict(dict)
        for k,M in A.items():group[k[i]][k]=M
        lo=min(group);hi=max(group)
        if lo==hi:continue
        g=list(a[1]);g[i]-=1
        h=list(b[1]);h[i]-=1
        for t in range(hi,lo,-1):
            R=group[t-1]
            for k,v in group.pop(t).items():
                if iszero(v):continue
                acc(R,plus(g,k),v if a[0]==1 else v*a[0])
                acc(R,plus(h,k),v if b[0]==1 else v*b[0])
            if len(R)>len(A)*1.04:break
        else:
            R={j:t for j,t in group[lo].items()if not iszero(t)}
            if len(R)<=len(A):A=R
    if show and len(A)<n0:print('reduced',n0,len(A),flush=True)
    return A
