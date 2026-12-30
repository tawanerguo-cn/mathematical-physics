"""Exact RV reduction, one fixed simplex point per nested loop shape.
No common integrated amplitude is defined by summing the different simplex densities.
"""
from v7reduce import *
from v7loop import param
def rows(src):
    d=json.load(gzip.open(root/('results/v7energy_'+src+'.json.gz')))
    for pair,t in d['pairs'].items():
        F=Fibre(tuple(map(int,pair)),*sample(4))
        for m,p,c in t:
            phi=P(list(map(Q,p)));lam=param(m)
            assert phi==sum(lam[i]*lam[j]*F.mass(m[i]^m[j]) for i,j in combinations(range(len(m)),2))
            for col,y in c.items():
                if y:yield pair,tuple(m),col,F,phi,decode(y)
def reduce(src):
    start=time.time()
    sizes=Counter();shape=defaultdict(set);kill=0;mx=0
    for pair,m,c,F,phi,y in rows(src):
        assert all(not j or f[0]*sum(f)>0 for f,j,k in y)
        d,a,t=hermite(y,F.H,phi)
        check(y,F.H,d,a,t,phi)
        rank=len(basis(a));sizes[rank]+=1
        assert rank<=10
        shape[pair,m].update(basis(a))
        if not rank:kill+=1
        mx=max(mx,max(j for f,j,k in y))
    assert max(map(len,shape.values()))<=10
    obj=dict(densities=sum(sizes.values()),pair_sectors=len(shape),size=dict(sizes),
        union_max=max(map(len,shape.values())),max_input_power=mx,zero_after_ibp=kill)
    print(src,obj,round(time.time()-start,2),flush=True)
    return obj
if __name__=='__main__':
    obj={s:reduce(s) for s in ('RVs','RVq','RVg')}
    (root/'results/v7energy_rv.json').write_text(json.dumps(obj,indent=2)+'\n')
