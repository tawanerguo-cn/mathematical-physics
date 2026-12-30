"""D-layer angular and moment projections. Usage in derivations/v5join.md."""
import json,time,sys,csv
from pathlib import Path
from multiprocessing import Pool
import numpy as np
from scipy.special import roots_legendre
from amplitude_qqg import stripped,ROOT
from v5d4_scan import req,project
R=ROOT/'results'
def vv(z):
    a,b,c=[float(stripped(z,nmax=n,channel='D')) for n in (63,84,100)]
    return [a,b,c]
def calc(task):
    m,n,x,w=task
    z=float(x)
    t=time.monotonic()
    r=np.array([req(x,n,i) for i in range(2)])
    ct=project(z,640)
    v=r-ct
    u=vv(x) if z>1e-4 and z<1-1e-4 else None
    print('m n z D3 D4, 2z(1-z) pole residuals+finite',m,n,x,u,v[:,3].sum(),v.sum(0)*2*z*(1-z),time.monotonic()-t,flush=True)
    return dict(m=m,n=n,z=x,w=w,real4=r.tolist(),ct4=ct.tolist(),delta=v.tolist(),VV=u)
def runs(m,n):
    a,b=roots_legendre(m)
    for u,v in zip(a,b):
        p=(u+1)*.5
        z=p*p*(3-2*p)
        yield m,n,'%.17g'%z,float(v*3*p*(1-p))
def start(k):
    file=R/'v5dm.json'
    data=json.loads(file.read_text()) if file.exists() else []
    jobs=[job for m,n in [(10,8),(16,10)] for job in runs(m,n) if not any((u['m'],u['n'],u['z'])==job[:3] for u in data)]
    with Pool(int(k)) as pool:
        for val in pool.imap_unordered(calc,jobs):
            data.append(val)
            file.write_text(json.dumps(data,indent=1)+'\n')
def grid():
    with (R/'amplitude_qqg_color.csv').open() as f:t={r['z']:float(r['D_colored'])/40 for r in csv.DictReader(f)}
    out={}
    for z in t:
        u=vv(z);print(z,t[z],u,flush=True)
        out[z]=dict(n63=u[0],n84=u[1],n100=u[2],archive=t[z])
    (R/'v5d3.json').write_text(json.dumps(out,indent=1)+'\n')
if __name__=='__main__':
    if sys.argv[1]=='grid':grid()
    elif sys.argv[1]=='start':start(sys.argv[2])
