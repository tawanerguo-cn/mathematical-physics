"""Partial fractions on the penultimate ray over Q(z), z the last ray."""
from v20jfull_reduce import *
def unilinear(ops,T,limit=500):
    for i,O in ops:
        bins=defaultdict(dict)
        for k,z in T.items():bins[k[i]][k]=z
        if not bins:return {}
        lo=min(bins);hi=max(bins)
        if lo==hi:continue
        for a in range(hi,lo,-1):
            B=bins[a-1]
            for k,z in bins.pop(a).items():
                if not z:continue
                for m,h in O:
                    u=plus(k,h)
                    B[u]=B.get(u,0)+m*z
            if len(B)>limit:break
        else:T={k:z for k,z in bins[lo].items()if z}
    return T
def contracted(R,d,ops):
    P=R.one
    for w,m in zip(R.powers,d):
        if m:P=mul(P,power(w,m))
    T=defaultdict(dict)
    for i,n,v in R.frac(d):
        c,k=mul(P,v)
        U=T[i,n];U[k]=U.get(k,0)+c
    outs=[]
    for h,U in T.items():
        V=unilinear(ops,U) if len(U)>3 else U
        outs.append((h,list((c,k)for k,c in (V if len(V)<len(U)else U).items()if c)))
    return outs
def partial(R,tab,D,ops,small,report=False):
    M=defaultdict(dict)
    off=[(i,a)for i,a in basis(D)if not deg(R.x.keys[i])[R.L.j]]
    for key,z in tab.items():
        m=tuple(key[i]if i is not None else 0 for i in R.act)
        M[m][key]=z
    tasks=defaultdict(dict)
    sizes=defaultdict(lambda:1000)
    Q0=0;S=0
    if report:print('late patterns',len(M),flush=True)
    for j,(d,G)in enumerate(M.items()):
        if len(G)>5:
            for i,a in off:G=descend(G,i,a,40000)
        L=contracted(R,d,ops)
        if report:
            Q0+=len(G)*sum(len(T) for k,T in L)
            S+=len(G)
            if j%100==99:print('patterns',j+1,S,Q0,flush=True)
        for k,z in G.items():
            y=[0]*R.y.n
            for a,b in R.hold:y[b]=k[a]
            for h,T in L:
                ans=tasks[h]
                for c,v in T:
                    u=plus(y,v);w=z if c==1 else z*c
                    if u in ans:ans[u]+=w
                    else:ans[u]=w
                if len(ans)>sizes[h]:
                    tasks[h]=small(ans)
                    sizes[h]=max(1000,2*len(tasks[h]))
    return tasks
