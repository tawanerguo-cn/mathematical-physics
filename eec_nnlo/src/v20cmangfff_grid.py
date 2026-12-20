"""Additional fixed-angle H4 quadratures for the independent FFF C check."""
import os,time,json,sys
os.environ['OPENBLAS_NUM_THREADS']=os.environ['OMP_NUM_THREADS']='1'
if __name__=='__main__':
    import v20rfseven_guard as guard
    guard.install(890)
from pathlib import Path
from math import fsum
import numpy as np
import v20ninepure_h4 as h
from v20ninepair_faces import edges
from v20virt_gpl import evaluate
ROOT=Path(__file__).resolve().parents[1]
DEST=ROOT/'results'
WORK=ROOT/'build/v20cmangfff'
WORK.mkdir(exist_ok=True,parents=True)
h.WORK=WORK
h.SCALAR=WORK/'scalar'
h.source.cache=WORK/'single'
def stage(z,tag,fn):
    path=DEST/f'v20cmangfff_{z}_{tag}.json'
    if path.exists():return json.loads(path.read_text(encoding='utf8'))
    start=time.perf_counter()
    print('start',z,tag,flush=True)
    out=fn()
    out.update(z=z,tag=tag,seconds=time.perf_counter()-start)
    tmp=path.with_suffix('.part')
    tmp.write_text(json.dumps(out,indent=1,allow_nan=False)+'\n',encoding='utf8')
    tmp.replace(path)
    print('saved',z,tag,round(out['seconds'],1),flush=True)
    return out
h.stage=stage
def face(z,n):
    def calc():
        f=edges(z,n,n//2+4,(1.8,1.2,1.8),True)
        return dict(n=n,edges=f[:,0].tolist())
    return stage(z,f'face_{n}',calc)
def debit(z):
    return stage(z,'debit',lambda:dict(ct=evaluate(str(z),digits=10)[:,0].tolist()))
def run(z,n,m,orders=(40,56)):
    def calc():
        weight=6*z*(1-z)
        x=debit(z)['ct']
        f=[np.asarray(face(z,r)['edges'])for r in orders]
        print('weight',weight,'debit',sum(x)*weight,'faces',[(v*weight).round(4)for v in f],flush=True)
        vals=[h.mapped(z,n,m,i,4,(1.12,1.03,1.))for i in (4,5,2,3,0,1)]
        y=[d['bulk']for d in sorted(vals,key=lambda d:d['part'])]
        g=f[-1]+y
        q=fsum(g)-sum(x)
        out=dict(orders=orders,ct=x,faces=f[-1].tolist(),bulk=y,H4=q,weighted=weight*q,
                 face_change=float(weight*abs(f[-1]-f[-2]).sum()),
                 precision_change=weight*sum(a['sumabs']for v in vals for a in v['checks']))
        print('H4',z,n,m,out,flush=True)
        return out
    return stage(z,f'H4_{n}_{m}',calc)
if __name__=='__main__':
    for arg in sys.argv[1:]:
        z,n,m,*q=arg.split(',')
        run(float(z),int(n),int(m),tuple(map(int,q))if q else (40,56))
