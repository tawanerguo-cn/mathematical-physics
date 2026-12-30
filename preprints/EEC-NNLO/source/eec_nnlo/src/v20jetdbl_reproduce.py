"""Single-threaded reproduction of the I=(7,11,15^k) block.
No options: replay the endpoint certificate and the complete saved assembly.
--full: compute all period tables from the tree-level numerator rows.
--checks: also run the independent tests, including the cubature convergence study.
"""
import sys,os,subprocess
from pathlib import Path
root=Path(__file__).resolve().parents[1]
def run(job):
    f,*args=job.split()
    path=root/('tests'if f.startswith('test-')else 'src')/('v20jetdbl_'+f.removeprefix('test-')+'.py')
    env=dict(os.environ,PYTHONPATH=os.pathsep.join(map(str,[root/'build/lib',root/'src'])),PYTHONIOENCODING='utf8',OPENBLAS_NUM_THREADS='1')
    print('started',path.name,*args,flush=True)
    subprocess.run([sys.executable,str(path),*args],check=True,cwd=root,env=env)
if __name__=='__main__':
    if '--full'in sys.argv:
        (root/'build').mkdir(exist_ok=True)
        for c in [4,0,1,2]:
            run('exact '+str(c));run('exact '+str(c)+' reverse')
        for job in ['lower one ind dbl cross','signed','shift 10 5','poly','y','sboundary','contract']:run(job)
    if '--checks'in sys.argv:
        for job in ['test-check','test-extra','test-extra signed','test-extra shifted','quad']:run(job)
    for job in ['residue','terminal','all']:run(job)
