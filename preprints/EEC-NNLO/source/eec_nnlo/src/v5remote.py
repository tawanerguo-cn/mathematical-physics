"""Standalone CPU batch on Colab or in a clean Linux working directory."""
import subprocess as sp,os,tarfile,time,sys,json,platform,pathlib
from concurrent.futures import ThreadPoolExecutor,as_completed
from pathlib import Path
Z=['.99','.5','.01','.95','.05','.9','.1','.75','.25']
def job(task):
    start=time.monotonic()
    args=[str(root/task[0]),*map(str,task[1:])]
    a=sp.check_output(args,cwd=root).decode()
    return dict(task=task,result=list(map(float,a.split())),seconds=round(time.monotonic()-start,3))
def batch():
    print('machine',platform.machine(),platform.python_version(),'nCPU',os.cpu_count(),'affinity',len(os.sched_getaffinity(0)),open('/proc/meminfo').readline().strip(),flush=True)
    print(sp.check_output(['g++','--version']).decode().splitlines()[0],flush=True)
    with tarfile.open('v5input.tgz') as t:
        t.extractall(root,filter='data')
    for s,f in [('v5d4','quad'),('v5d4_moment','moment'),('v5uv','uvld')]:
        sp.run(['g++','-O3','-std=c++17','-march=native','-DEXTENDED','-Ibuild','-Ibuild/v5d4','src/'+s+'.cpp','-o',f],cwd=root,check=True)
    tasks=[['quad',z,18,0] for z in Z]+[['quad',z,16,1] for z in Z]
    tasks+=[['moment',20,20,-2,j] for j in range(3)]
    tasks+=[['uvld',z,24,-3,3] for z in ['.5','.01','.99']]
    out=[]
    with ThreadPoolExecutor(min(8,len(os.sched_getaffinity(0)))) as P:
        for it in as_completed([P.submit(job,t) for t in tasks]):
            val=it.result()
            print(val['task'],val['seconds'],val['result'][:4],flush=True)
            out.append(val)
            Path('v5out.json').write_text(json.dumps(out,indent=1)+'\n')
if __name__=='__main__':
    root=Path('v5cpu').resolve()
    batch()
