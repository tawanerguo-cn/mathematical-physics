"""Locate the longest weight among a preassigned block of main z=.01 samples."""
from flow_production import *
from scipy.stats import qmc
def scan(i):
    seed=326711+7*100+i
    v=qmc.Sobol(8,seed=seed).random_base2(16)
    if i%4>=2:v,j=shape(v)
    else:j=np.ones(len(v))
    a=np.vstack([integrand(p,.01,2+i%2) for p in np.array_split(v,32)])*j[:,None]
    k=int(np.argmax(abs(a[:,3])))
    return dict(i=i,k=k,seed=seed,weight=a[k].tolist(),v=v[k].tolist(),jac=j[k],mean=a.mean(0).tolist())
if __name__=='__main__':
    with Pool(4) as p:data=p.map(scan,range(6))
    print(max(data,key=lambda x:abs(x['weight'][-1])))
    (ROOT/'results/flow_audit.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
