"""Independent sum of five-body callbacks with all wtsoft terms disabled."""
import tempfile
import v6ab_build as build
import v6ab_scan as scan
from v6ab_probe import inspect
from v9a_poles import A,W,SD,s,combine,ROOT
from v5ad_limits import make
from mpmath import mp
import numpy as np,json,re
from pathlib import Path

def disabled():
    import ctypes as ct
    old=build.blocks
    def blocks(n):
        for tag,src in old(n):
            if tag=='sub5':
                src,k=re.subn(r'wtsub\s*=\s*wtsub\s*\+\s*wtsoft','wtsub = wtsub',src,flags=re.I)
                assert k==7,k
            yield tag,src
    where=build.WORK
    try:
        with tempfile.TemporaryDirectory() as d:
            scan.WORK=build.WORK=Path(d)
            for obj in where.glob("*.o"): (Path(d)/obj.name).symlink_to(obj.resolve())
            build.blocks=blocks
            build.build(5,10)
            scan.kernel.cache_clear()
            return scan.kernel(5,10)
    finally:
        scan.WORK=build.WORK=where;build.blocks=old;scan.kernel.cache_clear()

def predicted(p,j):
    def term(i,k,l,r,gluon):
        I,K,L,R=p[[i,k,l,r]]
        m,n=combine(I,L,K)
        def E(a,b):return 2*s(a,b)/(s(a,p[j])*s(p[j],b))
        B=E(m,n)-E(I,K)-E(m,R)-E(n,R)+E(I,R)+E(K,R)
        P=SD(I,L,K)*A(m,n,R) if gluon else A(I,L,K)*A(m,R,n)
        return B*P*W([m,n,R])
    # zero based. Two reflected terms on each D or A leg. B has one assignment.
    D=term(0,3,6-j,1,True)+term(1,3,6-j,0,True) if j!=3 else 0
    X=term(0,1,6-j,3,False) if j!=3 else 0
    Y=term(0,1,4,5-j,False) if j!=4 else 0
    return np.array([(X-D)/32,Y/16])
def run():
    mp.dps=50
    ghost=disabled();orig=scan.kernel(5,10)
    def get(p,lib):
        import v6ab_probe
        func=v6ab_probe.kernel
        v6ab_probe.kernel=lambda *args:lib
        try:
            _,_,t,c=inspect(5,10,p=p)
            return np.array([t[0,k,:c[k]].sum() for k in [0,1]])
        finally:v6ab_probe.kernel=func
    out=[]
    from itertools import permutations
    for j in [2,3,4]:
        for l in [3,5,7,9]:
            h=mp.mpf(10)**(-l)
            p0=make(5,[],[j+1],h)
            P=np.array([[str(x) for x in (*v,e)]for v,e in p0],dtype=np.longdouble)
            diffs=[]
            for row in permutations([k for k in range(5) if k!=j]):
                p=P.copy();p[[k for k in range(5)if k!=j]]=P[list(row)]
                w=predicted(p,j)
                g=get(p,ghost);o=get(p,orig)
                diffs.append(np.abs([g+w,o])/(1e0/float(h)**2+abs(w)))
            err=np.max(diffs,axis=0)
            print(j,l,err,flush=True)
            out.append(dict(j=j+1,exponent=l,n=24,removed_plus_pred=err[0].astype(float).tolist(),full=err[1].astype(float).tolist()))
    return out
if __name__=='__main__':
    rows=run()
    (ROOT/'results/v15a_match.json').write_text(json.dumps(rows,indent=1)+'\n')
