"""Compare every batch with the independent original LP and NLP plane archives."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(930)
from v20r10_poles import *
from flint import fmpq_mpoly_ctx as Ctx
def check():
    X=Ctx.get(tuple('xyracgb'))
    x,y,r,a,c,g,b=X.gens()
    def compare(T):
        groups=defaultdict(dict)
        for (color,n,w,l,e),q in T.items():
            for j,v in enumerate(q.coeffs()[:cap]):
                if v:groups[color,n,w,l][e+(j,)]=v
        for k,D in groups.items():
            E=tuple(min(x)for x in zip(*D))
            p=X.from_dict({tuple(i-j for i,j in zip(e,E)):q for e,q in D.items()})
            p=p.compose(x,y,r,x+y,x+r,y+r,b)
            if p:p=p.compose(x,y,1-x-y,a,c,g,b)
            assert not p,k
        return len(groups)
    stats=[]
    for a0,z in P.bundles():
        old=read(P.file(a0,z))['rows']
        for n in (-1,0):
            T={(c,j,w,l,tuple(t)):-Series([Q(i)for i in y[:cap]],prec=cap)
               for c,j,w,l,t,y in old if j==n}
            q0=len(T)
            for i in range(a0,z,5):
                U={(c,j,w,l,tuple(t)):Series([Q(u)for u in v[:cap]],prec=cap)
                   for c,j,w,l,t,v in read(dest(i,i+5,n))}
                P.merge(T,U)
            nonzero=compare(T)
            stats.append([a0,z,n,q0,nonzero])
    write(results/'v20r10_poles_cross.json',dict(scope='All orders -1,0 through the double pole, zero difference on the energy simplex.',checks=stats))
    print('matched',len(stats),sum(x[-2]for x in stats),'nonidentical rational presentations',sum(x[-1]for x in stats),flush=True)
if __name__=='__main__':check()
