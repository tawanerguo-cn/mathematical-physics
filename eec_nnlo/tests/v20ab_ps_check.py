"""Recheck the largest fixed-mass PS discrepancy with fresh scrambled nets."""
import numpy as np
from scipy.stats import qmc
from pathlib import Path
from primary_fixed import mixed,ROOT
from v20ab_grid import ps,bind
import json,time

def check():
    u=.075
    z=.95
    seed=20621937
    b=bind(False)
    levels=[36,48,60]
    exact=[ps(u,n,b,[z])[0] for n in levels]
    samples=[]
    for i in range(16):
        pts=qmc.Sobol(5,seed=seed+i).random_base2(16)
        r=[]
        for x in np.array_split(pts,64):
            g=np.column_stack([x[:,:2],x[:,:2],x[:,2:]])
            r.append(mixed(g,u,[z])[:,0,0].mean())
        samples.append(np.mean(r))
    avg=np.mean(samples)
    se=np.std(samples,ddof=1)/4
    result=dict(z=z,u=u,grid=levels,PS=exact,seed=seed,power=16,samples=samples,
        avg=avg,se=se,difference_in_old_integrand_se=(exact[-1]-avg)/se)
    print(result,flush=True)
    (ROOT/'results/v20ab_ps_check.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n',encoding='utf-8')
if __name__=='__main__':check()
