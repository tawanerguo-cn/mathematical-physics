"""A single Mellin geometry for the angular transform and its endpoints."""
from v20kernel import *
from v20dd import fast_rays
from v16geom import factors
from v20input import save_lines
from v18rv_geom import setup as rvsetup
import time,sys
def bare4(e):
    P=polynomials(e)
    n=len(set(e))+2
    X=Ctx.get(tuple('g'+str(i)for i in range(n+1)));g=X.gens()
    return [p.compose(*g[:-1],*([X.constant(0)]*6),g[-1]) for p in P]
def one(p):return p.subs({str(p.context().gens()[-1]):1})
def base(cut,e,m):
    if cut=='UV':p=bare4(e)
    elif cut=='RR':p=factors(e,False)
    else:p=rvsetup((e,m))[0]
    p[3]=one(p[3])
    return p
def info(cut,V,e,M,p):
    n=V.shape[1]
    j=int(cut=='RR')+1
    B=np.stack([(V@np.array(supp(t)).T).min(1)for t in p],axis=1)
    uv=cut=='UV'
    slope=V@np.array([1]*(j+1)+[0]*(n-j-1))-B@np.array(
        [2 if uv else 3,3 if uv else 4,-1,2]+([2]if M else []))
    w=V[:,j]
    assert (slope<0).sum()==int(bool(M)),(cut,e,M,V[slope<0],slope[slope<0])
    if M:assert np.all(V[slope<0]==[0]*(n-len(M))+[1]*len(M))
    return B,slope,w
def make(cut):
    start=time.perf_counter();H=Counter();S=Counter();st=[]
    def records():
        for i,row in enumerate(getlines(cut)):
            e=row[0];m=row[1]if cut=='RV' else []
            P=base(cut,e,m)
            try:V=fast_rays(P,st,mode=3)
            except ArithmeticError:V=fast_rays(P,st,mode=1)
            B,s,w=info(cut,V,e,m,P)
            H.update(map(int,w));S.update(map(int,s))
            yield [e,m,V.tolist()]
            if i%100==99:print(cut,i+1,np.max(st,axis=0).tolist(),round(time.perf_counter()-start,2),flush=True)
    save_lines(results/('v20_M'+cut+'.jsonl.gz'),records())
    print(cut,len(st),sum(H.values()),dict(sorted(H.items())),dict(sorted(S.items())),flush=True)
if __name__=='__main__':
    for c in sys.argv[1:] or ['UV','RR','RV']:make(c)
