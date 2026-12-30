"""Reproducible diagnostics of the three-chart finite series.
Sobol replicates are diagnostics, not exact tail enclosures.
"""
from v20angbulk import *
import json
from pathlib import Path
def run():
    data=dict(colors=raw.cols,powers=[-2,-1,0],scope='R* only. Pilot values, inspect dispersion. No cut in any invariant. Exact volumes normalized to 1/144.',runs=[])
    where=root/'results/v20angbulk.json'
    def save():
        where.write_text(json.dumps(data,indent=1,allow_nan=False)+'\n',encoding='utf8')
    vol=[]
    for i in range(6):
        record=[float(sample(grid(16,8001+100*i+17*j),j,0)[1].mean()) for j in range(3)]
        print('volume',i,record,sum(record),flush=True)
        vol.append(record)
    data.update(volumes=vol,volume_mean=float(np.array(vol).sum(1).mean()),volume_se=float(np.array(vol).sum(1).std(ddof=1)/np.sqrt(len(vol))))
    save()
    for z,p,n in [('C',8,3),('0.50',6,2)]:
        for i in range(n):
            scale=[5,9,16][i]
            seed=942+i*421
            v=trial(z,p,seed,scale)
            data['runs'].append(dict(z=z,power=p,seed=seed,scale=scale,jets=v.sum(0).mean(0).tolist(),peak=(np.max(abs(v),axis=(0,1))/2**p).tolist()))
            save()
if __name__=='__main__':run()
