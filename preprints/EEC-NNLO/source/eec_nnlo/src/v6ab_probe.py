"""Per-event decomposition and finite-kernel tests."""
from v6ab_scan import kernel,trial,ROOT,qmc
import numpy as np
import json,ctypes as ct
from mpmath import mp
from fractions import Fraction
from scipy.linalg import cholesky
def inspect(n,mode,x=None,p=None):
    lib=kernel(n,mode)
    dtype=np.longdouble if mode!=8 else np.double
    terms=np.zeros((2,3,140),dtype=dtype)
    amps=np.zeros((3,3),dtype=dtype)
    count=np.zeros(3,dtype=np.int32)
    q=np.zeros((5,4),dtype=dtype)
    def ptr(v):return None if v is None else ct.c_void_p(v.ctypes.data)
    if p is not None:q[:n]=p
    lib.inspect(*map(ptr,(x,q,terms,amps,count)))
    return q[:n],amps,terms,count
def permatrix(p):
    E=p[:,3]
    return 2*(np.outer(E,E)-p[:,:3]@p[:,:3].T)
def point(s):
    G=np.zeros((4,4))
    G[np.triu_indices(4,1)]=list(map(Fraction,s))
    G+=G.T.copy()
    E=G.sum(axis=1)/2
    D=np.outer(E,E)-G/2
    vec=cholesky(D[:3,:3],lower=True)
    return np.column_stack([np.vstack([vec,-vec.sum(axis=0)]),E])
def refs(mode=10):
    rec=json.loads((ROOT/'results/v5cp_finite.json').read_text())
    errors=[]
    for r in rec['points']:
        p=point(r['S'])
        q,amps,terms,count=inspect(4,mode,p=p)
        y=inspect(4,mode,p=p[[1,0,3,2]])[1]
        obs=[*amps[:2,0],amps[2,0]/2,y[2,0]/2]
        want=[*map(float,r['gg']['cdr'][:2]),float(r['X']['cdr'][1]),float(r['Y']['cdr'][1])]
        err=max(abs(o-v)/(1+abs(v)) for o,v in zip(obs,want))
        errors.append(float(err))
    return errors
def involution():
    x=qmc.Sobol(9,seed=6513).random_base2(16)[[51932,25213,1037,37978]]
    out={}
    for mode in (8,10):
        data={}
        for n in (5,15):
            y=trial(n,mode,x,1e-6)
            data['original' if n==5 else 'folded']=(y[:,2]/65536).tolist()
        stats=[]
        for row in x:
            q=inspect(5,mode,x=row)[0]
            v=q.copy()
            def rot():return kernel(5,mode).image_test(ct.c_void_p(v.ctypes.data))
            ok=rot()
            assert rot()==ok
            stats.append([ok,float(np.max(abs(v-q)))])
        data['round_trip']=stats
        out[str(mode)]=data
    return out
def rays(mode=10):
    from v5ad_limits import make,rotate
    from itertools import combinations
    mp.dps=50
    out={}
    for n in ((4,5) if mode==10 else (4,)):
        for name in ['S'+str(i) for i in range(1,n+1)]+['C'+str(i)+str(j) for i,j in combinations(range(1,n+1),2)]:
            leg=list(map(int,name[1:]))
            col=[leg] if name[0]=='C' else []
            soft=leg if name[0]=='S' else []
            values=[]
            for j in (2,3,4,5):
                h=mp.mpf(10)**(-j)
                p=make(n,col,soft,h)
                ps=[p,rotate(p,leg)] if col and leg[0]>=3 else [p]
                t=[]
                for q in ps:
                    P=np.array([[str(x) for x in (*v,e)] for v,e in q],dtype=np.longdouble)
                    _,amps,v,count=inspect(n,mode,p=P)
                    t.append([[v[0,k,0],v[0,k,:count[k]].sum()] for k in range(3)])
                val=np.mean(t,axis=0)*10**(-2*j)
                values.append((val[:,1]/(1+abs(val[:,0]))).astype(float).tolist())
            out[str(n)+name]=values
    return out
def replay():
    x=qmc.Sobol(6,seed=6400).random_base2(15)
    y=trial(4,10,x,1e-6)
    i=np.unique(np.argsort(-abs(y[:,2:22]),axis=0)[:6])
    p=trial(4,16,x[i],1e-6)
    d=np.abs(p-y[i])[:,2:22]
    return dict(count=len(i),indices=i.tolist(),max_abs_per_replica=(d.max(axis=0)/len(x)).tolist(),
                peak_corrected=(d.sum(axis=0)/len(x)).tolist())
def run():
    d=dict(cdr_scaled_errors=refs(),image=involution(),rays=rays(),quad=rays(16),replay=replay())
    for k,L in d['rays'].items():
        if np.max(np.abs(L[-1]))>.01:print(k,np.array(L))
    (ROOT/'results/v6ab_probe.json').write_text(json.dumps(d,indent=1)+'\n')
    return d
if __name__=='__main__':run()
