"""Optional independent augmented fan. The main Mellin and C algorithms
in v20mellin and v20cmoment eliminate this extra variable analytically.
v=z/(1-z) is
an integration variable. u is a second, independent analytic regulator.
Always take [b^j] before [u^0].
"""
import json,gzip,time,sys
from pathlib import Path
from collections import Counter
from functools import lru_cache
from flint import fmpq_mpoly_ctx as Ctx
import numpy as np
from v20kernel import Family,ROOT,results,getlines,polynomials,supp,subdiv
from v20dd import fast_rays
from v17momentfan import extended
from v18rv_geom import setup as rvsetup
def moment_polys(e,M):
    """Four-body version of v17momentfan.extended; keep formal position for z."""
    P=polynomials(e,M);n=2+len(set(e))+len(M)
    R=Ctx.get(tuple('x'+str(i)for i in range(n+1+6+1)))
    g=R.gens();v=g[n]
    a=(*g[:n],*g[n+1:-1])
    out=[p.compose(*a,R.constant(0))for p in P]
    out[3]+=v*P[3].compose(*a,R.constant(1))
    return out+[1+v]
def raw_moment_polys(cut,e,M):
    if cut=='RR':return extended(e,False)
    if cut=='RV':return rvsetup((e,M),True)[0]
    P=moment_polys(e,M);n=2+len(set(e))
    g=P[0].context().gens()
    C=Ctx.get(tuple('q'+str(i)for i in range(n+2)))
    x=C.gens()
    return [p.compose(*x[:-1],*([C.constant(0)]*6),x[-1])for p in P]
def moment_table(cut,first=0,last=None):
    if cut=='RR':
        records=json.loads((results/'v17momentfan.json').read_text(encoding='utf8'))
        rows=[(e,[],n,r)for e,n,r,_ in records]
    elif cut=='RV':
        records=json.loads((results/'v18rv_geom.json').read_text(encoding='utf8'))
        rows=[(e,m,n,r)for e,m,_,_,r,n in records]
    elif cut=='UV':rows=[(e,[],None,[])for e,r in getlines('UV')]
    else:raise ValueError(cut)
    t=time.time();allv=[];S=Counter();stats=[]
    stop=len(rows)if last is None else last
    for i in range(first,stop):
        e,m,n,r=rows[i];p=raw_moment_polys(cut,e,m)
        try:V=fast_rays(p,stats,mode=1)
        except ArithmeticError:V=fast_rays(p,stats,mode=3)
        if n is not None:
            assert len(V)==n,(i,n,len(V))
            assert all(w in V.tolist() for w,l,s in r)
        S.update(map(int,V[:,-1]))
        allv.append([e,m,V.tolist()])
        if (i+1)%100==0 or i==stop-1:
            print(cut,i+1,sum(len(q[-1])for q in allv),np.max(stats,axis=0).tolist(),round(time.time()-t,2),flush=True)
    print('v directions',sorted(S.items()),flush=True)
    if first==0 and last is None:
        (results/('v20mfans_'+cut+'.json.gz')).write_bytes(gzip.compress(json.dumps(allv,separators=(',',':')).encode('utf8'),mtime=0))
    return allv
if __name__=='__main__':
    for mode in sys.argv[1:]or ['UV']:moment_table(mode)
