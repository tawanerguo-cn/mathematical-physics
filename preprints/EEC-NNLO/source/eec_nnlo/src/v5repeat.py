"""Recompute selected channels after algebraically stabilizing determinants."""
from pathlib import Path
import os,subprocess as sp,sys,time,json,tarfile
from concurrent.futures import ThreadPoolExecutor,as_completed
def batch():
    root=Path("v5b").absolute()
    with tarfile.open('v5b.tgz') as tr:tr.extractall(root,filter="data")
    os.chdir(root)
    for s,f in [('src/v5d4.cpp','quad'),('src/v5d4_moment.cpp','moment'),('src/v5uv.cpp','uvld')]:
        sp.run(['g++','-std=c++17','-O3','-march=native','-DEXTENDED','-Ibuild/v5d4','-Ibuild','-Isrc',s,'-o',f],check=True)
    tasks=[['quad',z,16,1] for z in ['.25','.75','.5','.99']]+[['uvld',z,24,-3,3] for z in ['.5','.01','.99']]+[['moment',20,20,-3,k] for k in range(3)]
    def run(t):
        start=time.monotonic()
        p=sp.run(['./'+t[0],*map(str,t[1:])],capture_output=True,text=True)
        return dict(task=t,seconds=round(time.monotonic()-start,3),status=p.returncode,err=p.stderr,result=list(map(float,p.stdout.split())))
    out=[]
    with ThreadPoolExecutor(8) as P:
        for item in as_completed([P.submit(run,t) for t in tasks]):
            x=item.result();out.append(x)
            print(x['task'],x['status'],x['seconds'],x['err'],x['result'][:4],flush=True)
            Path('../v5b.json').write_text(json.dumps(out,indent=1)+'\n')
if __name__=='__main__':batch()
