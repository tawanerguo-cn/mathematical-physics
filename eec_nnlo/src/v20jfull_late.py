"""Late-stage pole recurrence with exact polynomial collection inside each order."""
from v20jfull_reduce import basis,descend
from v20raypush import *
contract_scalar=False
def reduced(tab,L,report=False):
    cap=next(iter(tab.values())).nrows()
    R=Reduction(L,cap-1)
    sh=jump(1,cap)
    ops=basis(L.outconn)
    def small(G):
        if len(G)<15:return G
        for i,p in ops:G=descend(G,i,p,40000)
        return G
    tasks=defaultdict(dict);out={}
    if contract_scalar:
        from v20jfull_uni import partial
        tasks=partial(R,tab,L.D,ops,small,report)
    else:
        grouped=defaultdict(dict)
        for d,y in tab.items():
            grouped[tuple(d[j]for j in R.act if j is not None)][d]=y
        off=[(i,a)for i,a in basis(L.D)if not deg(R.x.keys[i])[L.j]]
        for grp in grouped.values():
            if len(grp)>12:
                for i,a in off:grp=descend(grp,i,a,40000)
            for d,y in grp.items():
                for i,n,(c,h)in R.split(d):
                    target=tasks[i,n]
                    acc(target,h,y if c==1 else y*c)
                    if len(target)>900:tasks[i,n]=small(target)
    if report:print('late partial',sum(map(len,tasks.values())),flush=True)
    while any(n!=-1 for i,n in tasks):
        i,n=max(tasks,key=lambda t:abs(t[1]+1))
        m=n+1
        if i:
            assert n<-1
            c,k=power(R.delta[0,i],m)
            tails={(k,0):R.H0*(-c)}
        elif n<0:tails={k:-v for k,v in R.ends(False,-m,0).items()}
        else:tails=R.ends(True,m,0)
        tails=[(k,jump(v,cap),M)for (k,v),M in tails.items()if v<cap and M]
        ks={}
        for j in range(R.s):
            if j==i or not L.M[j]:continue
            d=[0]*R.s;d[i]=m;d[j]-=1
            for a,u,(c,k)in R.frac(tuple(d)):
                if (a,u)==(i,n):continue
                assert abs(u+1)<abs(m)
                acc(ks,(a,u,k),-c*L.M[j])
        W=(L.right if n>=0 else L.M[i])*Q(-1,m)
        G=small(tasks.pop((i,n)))
        for h,y in G.items():
            r=(sh*y)*Q(1,m)
            if not r:continue
            t=r
            for _ in range(cap-2):
                t=sh*t*W
                if not t:break
                r+=t
            for k,S,M in tails:
                y=S*r
                if y:acc(out,plus(h,k),y*M)
            for (a,u,k),M in ks.items():acc(tasks[a,u],plus(h,k),r*M)
        if len(out)>2000:out=small(out)
    for (i,n),group in tasks.items():
        for h,y in small(group).items():acc(out,h,y*R.E[i])
    R.frac.cache_clear();R.ends.cache_clear();R.red.cache_clear()
    return small({k:v for k,v in out.items()if v})
