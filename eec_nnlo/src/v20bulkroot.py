"""Direct fixed-angle detector roots, with explicit ordering of the other four energies."""
from v20bulk import *
from itertools import combinations,permutations
from scipy.stats import qmc
import json

pairs=list(combinations(range(5),2))
def branches(raw,j,rev=0,z=.5,rot=2,ext=0):
    k=(10*raw[:,0]).astype(int)
    idx=(24*raw[:,1]).astype(int)
    Q=np.c_[10*raw[:,0]-k,24*raw[:,1]-idx,raw[:,2:5]]
    pow=np.array([1.4,1.4,1.4,1.8,1.8])
    x,y,h,t,u=(Q**pow).T
    xyz=np.column_stack([np.ones((len(Q),5)),2*t,2*u,2*np.pi*raw[:,5:]])
    v=np.zeros((len(Q),5,5))
    for q,(a,b) in enumerate(pairs):
        forget=b if rev&1 else a
        order=np.array(list(permutations([r for r in range(5) if r!=forget])))
        i=np.where(k==q)[0]
        if not len(i):continue
        p=order[idx[i]]
        xyz[i,p[:,1]]=x[i];xyz[i,p[:,2]]=x[i]*y[i];xyz[i,p[:,3]]=x[i]*y[i]*h[i]
        v[i]=projected(j,xyz[i],z,rot,rev,ext,q)
    jac=240*np.prod(pow/Q,axis=1)
    return v,jac,xyz,k
def probe(n,seed,rev):
    rows=[]
    for j in range(3):
        raw=qmc.Sobol(7,bits=48,seed=seed+787*j).random_base2(n)
        v,w,y,k=branches(raw,j,rev)
        u=(v[:,4]@weights)*w/len(v)
        i=np.argmax(abs(u));q=k[i]
        chk=projected(j,y[i],.5,2,rev,1,int(q))[0,4]@weights*w[i]/len(v)
        rows.append(dict(chart='ABC'[j],sum=float(u.sum()),peak=float(u[i]),index=int(i),
             pair=list(pairs[q]),peak_ext=float(chk),row=y[i].tolist(),nonzero=int(np.count_nonzero(u))))
    print(seed,rev,[(round(x['sum'],1),round(x['peak'],1)) for x in rows],flush=True)
    return dict(power=n,seed=seed,orientation=rev,rows=rows,total=sum(x['sum'] for x in rows))
if __name__=='__main__':
    data=dict(scope='Direct root z=1/2, stress test only. Sparse branch occupancy, no tail or precision bound.',runs=[])
    for seed in (32847,36897,41573):
        for rev in (0,1,2,3):data['runs'].append(probe(7,seed,rev))
    data['oriented']={str(seed):[sum(x['total'] for x in data['runs'] if x['seed']==seed and x['orientation']//2==kind)/2
                              for kind in (0,1)] for seed in (32847,36897,41573)}
    (root/'results/v20bulkroot.json').write_text(json.dumps(data,indent=1)+'\n',encoding='utf-8')
