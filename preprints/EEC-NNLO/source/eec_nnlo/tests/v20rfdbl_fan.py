"""Unregulated-face check for the four-ray Cauchy chart and the shifted forest."""
from v20rfdbl_dbl import project,factors,fkey
from v20rfdbl import save,colors
from v20fan import dd
import numpy as np
from functools import lru_cache

@lru_cache(None)
def normals():
    # Rays in R,Q,W,S. The physical Cauchy exponents are (0,4b) at
    # Q=0 and (0,-4b) at infinity, by inversion. The third formal
    # eigenmode in each local residue is absent by the initial data.
    supports=[np.asarray([m[:4]for m,c in fkey(f)],dtype=np.int64)for f in factors()]
    parts=[u for u in supports if len(u)>1]
    I=np.eye(len(parts),dtype=np.int64)
    A=np.vstack([np.c_[p,np.tile(I[i],(len(p),1))]for i,p in enumerate(parts)])
    V=dd(A)[:,:4]
    V=V[V.any(axis=1)]
    B=np.asarray([np.min(V@q.T,axis=1)for q in supports]).T
    slopes=B@np.array((1,2,0,-2,0,-2,1,1,1,0,-8,0))
    return V,B,slopes

def audit(Y):
    V,B,slopes=normals()
    minord=np.full(len(V),10**7,dtype=np.int64)
    L=list({e for e,i in Y})
    for j in range(0,len(L),4096):
        W=B@np.asarray(L[j:j+4096],dtype=np.int64).T
        minord=np.minimum(minord,np.min(W,axis=1)+V.sum(axis=1))
    data=[(list(map(int,v)),int(a),int(a+4*abs(v[1])),int(t))for v,a,t in zip(V,slopes,minord)]
    bad=[z for z in data if z[-1]<=0 and 0 in z[1:3]]
    return data,bad

if __name__=='__main__':
    import sys
    out={}
    for c in list(map(int,sys.argv[1:]))or [0,1,2,4]:
        rays,bad=audit(project(1,c))
        print(c,len(rays),bad,flush=True)
        out[colors[c]]=dict(rays=rays,bad=bad)
    save(1,'dbl_fan',out)

