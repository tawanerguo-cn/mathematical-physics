"""Test the Newton fan before choosing the transverse-coordinate chart.

A single strictly positive intercept on every b-independent ray suffices
to exclude a pole in a separate Q^(-rho) tilt at generic b. We include
all powers of rho from the mixed S/J inputs, even those discarded in FP.
"""
from v20rfseven_rows import results,manifest,read
from v20rfamix_base import rows
from v20rfseven_raw import Raw,ang
from v20jetsch import tensors
from v20rayaudit import audit
from v20rfour import degree
from collections import Counter,defaultdict
from functools import lru_cache
from v20rfbeam_extra_base import names,split,orientation,pattern
import json

def inputs():
    out=defaultdict(set)
    for name,q in manifest(1)['groups'].items():
        p,K=tuple(q['p']),tuple(q['K'])
        if (not q['cycle']and name not in names
            and (p not in ((0,1),(1,2),(0,3),(2,3))or set(K)-{5,7,9})):continue
        for i,I,J,c,L in read(name,1):
            for j,x,d,n,v,r in L:out[p,K].add((I,J,tuple(x),tuple(d)))
    for branch in ('S','J','direct'):
        for I,J,l,V in rows(branch):
            if I!=(7,15):continue
            for c,j,x,d,n,w,r in V:
                p=tuple(i for i,k in enumerate(d)if k<0)
                if p not in (((0,2),)if branch=='direct'else ((0,1),(1,2))):continue
                out[p,tuple(sorted(set(J)))].add((I,J,x,d))
    for key,T in orientation(split()[1]).items():
        p,m=pattern(key)
        for W in T.values():
            for j,J,x,d in W:out[p,(m,)].add(((7,15),J,x,d))
    return out

def intercept(R,v,L):
    def nu(t):
        return min(sum(a*b for a,b in zip(m,v))for m,f in t.terms()if f)
    U,F=nu(R.U),nu(R.F)
    def S(m):return min(v[j]for j in range(4)if (m>>j)&1)
    @lru_cache(None)
    def angular(d,a):
        a0=sum(-t*(v[i]+v[j])for t,(i,j)in zip(d,ang))
        a0+=sum((-1-t)*v[7+i]for i,t in enumerate(d)if t<0)
        return (a0+(4-a)*(v[0]+v[1])
                +min(m*U+n*F+nu(H)for m,n,H,w in tensors((7,15),R.p,d)))
    return min(sum(v)+sum(k*t for k,t in zip(x,v))
               +(-5+degree(I,J,x))*S(15)-sum(S(m)for m in J)
               +angular(d,len(I)-sum(d)) for I,J,x,d in L)

def run():
    out=[]
    for (p,K),L in sorted(inputs().items()):
        R=Raw(p,K)
        active=R.var[1:]
        rays=audit(R.D,{(0,)*R.Z.n},active,False)
        checks=[]
        for w,n,m in rays:
            if n:continue
            v=[0]*12
            for j,t in zip(active,w):v[j]=int(t)
            a=intercept(R,v,L)
            checks.append(dict(v=v,min_m=int(a)))
        t=dict(p=p,K=K,patterns=len(L),rays=len(rays),zero_slope=checks)
        print(t,flush=True)
        out.append(t)
    assert all(u['min_m']>0 for t in out for u in t['zero_slope'])
    d=dict(method='Raw U,F before angular IBP. Active axes are all except the fixed energy x0.',
           total_rays=sum(t['rays']for t in out),supports=out)
    (results/'v20rfbeam_fan.json').write_text(json.dumps(d,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':run()

