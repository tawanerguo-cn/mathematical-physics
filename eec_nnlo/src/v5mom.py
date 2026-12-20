import json,subprocess,sys
from pathlib import Path
from multiprocessing import Pool
root=Path(__file__).resolve().parents[1]
def run(job):
    n,a,d,mode,p=job
    v=subprocess.check_output([root/'build/v5d4/moment',str(n),str(a),str(d),str(p),'.5',str(mode)])
    return dict(n=n,az=a,d=d,fast=mode,k=p,val=list(map(float,v.split())))
if __name__=='__main__':
    rows=[]
    with Pool(int(sys.argv[1])) as P:
        for row in P.imap_unordered(run,[(n,a,-3,mode,p) for n,a,mode in [(14,14,0),(24,16,1),(18,16,0),(30,18,1)] for p in range(3)]):
            print(row,flush=True);rows.append(row)
            (root/'results/v5mom.json').write_text(json.dumps(rows,indent=1)+'\n')
