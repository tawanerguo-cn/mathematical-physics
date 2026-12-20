"""Fixed-angle scan, retains all raw Laurent coefficients."""
from pathlib import Path
import numpy as np
import json,subprocess,time,sys
from v5d4_ct import project
ROOT=Path(__file__).resolve().parents[1]
work=ROOT/'build/v5d4'
points=['.5','.25','.75','.1','.9','.05','.95','.01','.99']
def req(z,n,mode,d=None,delta=None,tiny=None):
    args=[str(work/'quad'),z,str(n),str(mode)]
    if d is not None:args.append(str(d))
    if delta is not None:args.append(str(delta))
    if tiny is not None:args.append(str(tiny))
    result=list(map(float,subprocess.check_output(args).split()))
    assert len(result)==4 and np.isfinite(result).all()
    return result
def run(group,nlist):
    dst=work/(group+'.json')
    out=json.loads(dst.read_text()) if dst.exists() else {}
    for n in nlist:
        for z in points:
            k='n'+str(n)
            D=out.setdefault(z,{})
            if k in D:continue
            D[k]=[req(z,n,0),req(z,n,1)]
            delta=np.array(D[k])-project(float(z),640)
            print(group,n,z,delta.tolist(),delta[:,3].sum(),flush=True)
            dst.write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':run(sys.argv[1],list(map(int,sys.argv[2:])))
