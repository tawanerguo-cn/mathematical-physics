"""Audit possible unregulated poles in each factored Euler integral."""
from v20fan import dd
from v20rayform import *
import numpy as np
def audit(D,A,active,show=True):
    keys=Set(D).keys
    vec=np.array([int(D[k][0,0])for k in keys])
    M=np.array(list(A))
    sup=[np.array([[h[i]for i in active]for h,v in f],dtype=np.int64)for f in keys]
    parts=[u for u in sup if len(u)>1]
    I=np.eye(len(parts),dtype=np.int64)
    T=np.vstack([np.c_[p,np.tile(I[i],(len(p),1))]for i,p in enumerate(parts)])
    V=dd(T)[:,:len(active)]
    V=V[V.any(axis=1)]
    B=np.array([np.min(V@q.T,axis=1) for q in sup]).T
    n=(B@vec)
    W=V.sum(1)[:,None]+B@M.T
    m=W.min(axis=1)
    bad=np.flatnonzero((n==0)&(m<=0))
    val=[(v.tolist(),int(a),int(b))for v,a,b in zip(V,n,m)]
    if show:print('input',len(A),'rays',len(V),'unshifted',[val[i]for i in bad],flush=True)
    return val
if __name__=='__main__':
    from v20cycle import *
    ctx.cap=14
    for k in [((13,15),(1,2,4),(13,)),((13,15,15),(1,2,4),()),((13,15),(0,3,4),(5,))]:
        S=Cycle(k[0],k[2])
        T=S.expression(orient(k,4)[1])
        audit(S.D,T,[0,2,3,4,6,7,8])
