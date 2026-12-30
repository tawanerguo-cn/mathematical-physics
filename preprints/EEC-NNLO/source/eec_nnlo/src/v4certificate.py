"""Check each ray, all leading monomials on each cone and the common h pole grid.
No graph numerator is required for an upper bound on the singularity lattice.
"""
from v4global import *
import numpy as np
from math import lcm
from fractions import Fraction
def parse(name):
    n,h,t,j=name.split('_')
    return int(n),tuple(map(int,h)),tuple(map(int,t)) if t!='0' else (),int(j)
def slope(name,R):
    n,h,t,j=parse(name)
    r=n-2
    V=np.cumsum(R[:,r:r+max(h)],axis=1)
    # weights in h with measure dq/q; invariant exponents in half-units.
    B=4*R[:,:r].sum(axis=1)+2*sum(V[:,i-1] for i in h[-r:])
    S={}
    for e,l in zip(combinations(range(n),2),h):
        S[e]=sum((R[:,i-2] for i in e if i>=2),start=np.zeros(len(R),dtype=np.int64))+(V[:,l-1] if l else 0)
    u=np.min(list(S.values()),axis=0)
    B-=2*n*u
    if t:
        M=canon_masks(t)
        a=[R[:,k] for k in range(R.shape[1]-len(t),R.shape[1])]
        a.insert(j,np.zeros(len(R),dtype=np.int64))
        f=np.min([a[i]+a[k]+s for i,k in combinations(range(len(M)),2) for e,s in S.items()
                 if all((M[i]^M[k])>>p&1 for p in e)],axis=0)
        B+=2*(f-u)
    return B
def group(p):
    n,h,t,j=parse(p)
    return 'RR' if n==5 else ('RV' if t else 'UV')
def aggregate():
    apps={p:(w,d,r,s) for p,w,d,r,s in jobs()}
    stats={g:Counter() for g in ('RR','RV','UV')}
    seen=set();records={};tally={g:Counter() for g in stats}
    data=[]
    for i in range(6):
        f=open(ROOT/f'build/v4cells{i}')
        for row in open(ROOT/f'build/v4fan{i}'):
            p,w,d,num,nr,md,ml,hashcode,volume,nonsimple=row.split()
            w,d,num=map(int,(w,d,num))
            assert p not in seen and apps[p][:2]==(w,d)
            seen.add(p);g=group(p)
            v=stats[g];v['problems']+=1;v['cones']+=num;v['including_orders']+=num*w
            v['max_abs_det']=max(v['max_abs_det'],int(md));v['max_ray_norm']=max(v['max_ray_norm'],int(ml))
            ss=apps[p][3]
            rows=[next(f).split() for _ in range(num)]
            assert all(x[0]==p for x in rows)
            mat=np.array([x[1:] for x in rows],dtype=np.int64)
            R=mat[:,1:].reshape(num,d,d)
            assert np.max(abs(R))<=8 and d<=9
            # Independent double check of orientation and cone integral.
            dets=np.abs(np.linalg.det(R))
            assert np.max(np.abs(dets-mat[:,0]))<1.e-9
            den=np.prod(np.abs(R).sum(axis=2),axis=1)
            count=Counter(zip(map(int,mat[:,0]),map(int,den)))
            vol=sum(F(j*k,l) for (k,l),j in count.items())
            assert vol==2**apps[p][2]
            V,I=np.unique(R.reshape(-1,d),axis=0,return_inverse=True)
            I=I.reshape(num,d)
            assert len(V)==int(nr)
            for mon in ss:
                a=V@np.array(mon,dtype=np.int64).T
                # There must be a single monomial minimal along every ray.
                assert np.all(np.any(np.all((a==a.min(axis=1,keepdims=True))[I],axis=1),axis=1))
            B=slope(p,V)
            assert B.min()>=0
            tally[g].update(map(int,B))
            v['rays']+=len(V);v['max_slope']=max(v['max_slope'],int(max(B)))
            records[p]=[w,num,len(V),int(md),int(ml),int(vol),int(hashcode),sorted(set(map(int,B)))]
        assert not f.read().strip()
    assert seen==set(apps)
    print(stats,tally)
    result=dict(atlas=stats,slope_counts=tally,
        row_keys=['angular_charts','cones','distinct_rays','max_det','max_norm','integrated_log_volume','fingerprint','h_slopes'],
        rows=records)
    (ROOT/'results/v4certificate.json').write_text(json.dumps(result,sort_keys=True,separators=(',',':'))+'\n')
if __name__=='__main__':aggregate()
