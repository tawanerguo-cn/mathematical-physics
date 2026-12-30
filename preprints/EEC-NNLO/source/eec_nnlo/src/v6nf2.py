"""Born-normalized Fff under the actual signed measurement used by the other strata."""
import numpy as np, mpmath as mp, json,sys,csv
from pathlib import Path
base=Path(__file__).resolve().parents[1]
zs=np.array([.01,.05,.1,.25,.5,.75,.9,.95,.99])
def kernel(t):
    d=t-np.log(zs/(1-zs))
    return np.exp(-d*d/2)*(15-10*d*d+d**4)/(8*np.sqrt(2*np.pi)*zs*(1-zs))
def evalgrid():
    from eec import Cff
    mp.mp.dps=82
    path=base/'data/v6nf2.jsonl'
    with path.open('w') as w:
        for n in range(-56,57):
            t=mp.mpf(n)/4
            z=1/(1+mp.exp(-t))
            f=Cff(mp.nstr(z,68),digits=16)*z*(1-z)
            print(json.dumps(dict(n=n,f=mp.nstr(f,21))),file=w,flush=True)
def run():
    rows=[json.loads(j) for j in (base/'data/v6nf2.jsonl').read_text().splitlines()]
    assert [r['n'] for r in rows]==list(range(-56,57))
    a=np.array([kernel(r['n']/4)*float(r['f'])/4 for r in rows])
    truth=json.loads((base/'results/moments_exact.json').read_text())['total'][2]
    with open(base/'results/v6nf2.csv','w') as out:
        wr=csv.writer(out);wr.writerow(['z','Fff','grid_change','edge_strip'])
        for row in zip(zs,a.sum(0),a.sum(0)-2*a[::2].sum(0),np.sum(abs(a[np.r_[0:4,-4:0]]),0)):
            wr.writerow(row)
        wr.writerow(['I0',float(truth['decimal'])/3,0,0])
    print((base/'results/v6nf2.csv').read_text())
if __name__=='__main__':
    if 'grid' in sys.argv:evalgrid()
    run()
