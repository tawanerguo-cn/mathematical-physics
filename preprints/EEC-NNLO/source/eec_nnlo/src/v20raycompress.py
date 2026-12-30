"""Exact common-denominator reduction of homogeneous energy powers.
For a missing pivot P and P=sum M, descend the degree by Horner's rule.
"""
from v20rayform import *
@lru_cache(None)
def binary(K):
    bases={f:i for i,f in enumerate(K)}
    ops=[]
    for i,f in enumerate(K):
        if len(f)<=1:continue
        for j,A in enumerate(K):
            if len(A)>=len(f)or not set(A).issubset(f):continue
            B=tuple(z for z in f if z not in A)
            if B in bases:
                ops.append((len(f),i,j,bases[B]))
                break
    return tuple(sorted(ops,reverse=True))

def decrease(tab,i,j,k):
    bins=defaultdict(dict)
    for key,z in tab.items():bins[key[i]][key]=z
    lo=min(bins);hi=max(bins)
    if hi==lo:return tab
    for t in range(hi,lo,-1):
        D=bins[t-1]
        for key,M in bins.pop(t).items():
            if iszero(M):continue
            x=list(key);x[i]-=1
            x[j]+=1;acc(D,tuple(x),M)
            x[j]-=1;x[k]+=1;acc(D,tuple(x),M)
    return {k:v for k,v in bins[lo].items()if not iszero(v)}
def common(tab,keys,report=False):
    K=tuple(sorted(keys))
    for q,i,j,k in binary(K):
        if not tab:break
        m=len(tab)
        S=decrease(tab,i,j,k)
        if len(S)<=len(tab)*1.07:tab=S
        if report:print('combine',pp(K[i]),m,len(S),len(tab),flush=True)
    return tab
