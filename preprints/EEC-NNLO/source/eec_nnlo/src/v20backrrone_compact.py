"""Exact common-denominator recombination on the two last axes."""
def recombine(D,V):
    from v20rayform import Set,fkey,ring
    K=Set(D)
    ix,iy=(K.lookup[fkey(x)]for x in ring().gens()[:2])
    def merge(T):
        if len(T)<2500:return T
        for j,f in sorted(enumerate(K.keys),key=lambda x:len(x[1])):
            if j in (ix,iy):continue
            low=min(k[j] for k in T);high=max(k[j] for k in T)
            if low==high:continue
            lev=[{}for _ in range(high-low+1)]
            for k,r in T.items():lev[k[j]-low][k]=r
            T.clear()
            for m in range(high-low,0,-1):
                U=lev[m-1]
                for k,r in lev[m].items():
                    if not r:continue
                    for e,a in f:
                        assert not any(e[2:])
                        g=list(k);g[ix]+=e[0];g[iy]+=e[1];g[j]-=1
                        h=tuple(g)
                        w=r*a if a!=1 else r
                        U[h]=U[h]+w if h in U else w
                lev[m].clear()
            T={k:v for k,v in lev[0].items()if v}
            if not T:break
        return T
    return {c:merge(T)for c,T in V.items()if T}
