"""All four-parton Born sources to O(eps), no fitted boundary constants."""
from v5uvgen import ROOT,generator
import subprocess, json,time,sys,hashlib
from pathlib import Path
import numpy as np
from v4b_uv import counterterm
def build(slow=False):
    generator()
    name='v5uv_ld' if slow else 'v5uv'
    cmd=['g++','-std=c++17','-O3','-march=native','-Ibuild','src/v5uv.cpp','-o','build/'+name]
    if not slow:cmd.append('-DFAST5')
    subprocess.run(cmd,cwd=ROOT,check=True)
def job(args):
    z,n,d,r,slow=args
    exe='v5uv_ld' if slow else 'v5uv'
    t0=time.time()
    y=subprocess.check_output([ROOT/'build'/exe,z,str(n),str(d),str(r)])
    X=np.fromstring(y,sep=' ').reshape(4,4,4)
    assert np.isfinite(X).all()
    v=X.sum(axis=0)
    t=np.array([v[0]+v[3],v[1]-v[3]/2,v[2]])
    u=np.array(counterterm(t.tolist()))
    ref=json.loads((ROOT/'results/v4b_uv.json').read_text())['points'][z[1:]]
    y=np.array(ref['UV'])
    err=abs(u-y)/(1+abs(y))
    print('test',*args,round(time.time()-t0,2),u[2,-1],err.max(axis=0),flush=True)
    return dict(z=z,n=n,d=d,r=r,extended=slow,parts=X.tolist(),T=t.tolist(),U=u.tolist(),old=y.tolist(),err=err.tolist())
def main():
    from multiprocessing import Pool
    if sys.argv[1]=='build':build();build(True);return
    jobs=[]
    if sys.argv[1]=='base':
        jobs=[('0.5',n,-3,4,False) for n in [10,16,22,28,34]]+[('0.5',16,-3,4,True)]
    if sys.argv[1]=='grid':
        jobs=[(z,n,-3,r,False) for n,r in [(16,3),(26,3)] for z in (ROOT/'data/nine_z.txt').read_text().split()]
    if sys.argv[1]=='tune':
        jobs=[(z,18,d,r,False) for z in ('0.01','0.5','0.99') for d,r in [(-2,2),(-3,2),(-2,3),(-3,4)]]
    out=ROOT/('results/v5uv_'+sys.argv[1]+'.json')
    doc=dict(note='W includes unordered pairs, dPi4 normalization, no NLO matching used for the new values. Errors=abs(delta)/(1+abs(ref)), same upstream traces, different coordinates and angular integration.',parts=['corner','edgeX','edgeY','bulk'],sources=['ggFF','ggFA','D','E'],T=['FF','FA','Ff'],T_powers=[-2,-1,0,1],U=['FFF','FFA','FAA','FFf','FAf','Fff'],U_powers=[-3,-2,-1,0],points=[])
    with Pool(int(sys.argv[2])) as pool:
        for p in pool.imap_unordered(job,jobs):
            doc['points'].append(p)
            out.write_text(json.dumps(doc,indent=1)+'\n')
if __name__=='__main__':main()
