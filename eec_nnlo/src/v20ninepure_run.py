"""Single-worker staged refinements. Each component can resume independently."""
from v20rfseven_guard import install,usage
if __name__=='__main__':install(930)
from v20ninepure import ROOT,DST,stage,get,put,ANGLES,LEVELS,real,four,np,sys,time
from v20ninepure_exchange import LEVELS as XLEVEL,evaluate,export
from v20ninepure_summary import report
import traceback
def run(tasks,angles=ANGLES):
    failed=[]
    for task in tasks:
        for z in angles:
            start=time.perf_counter()
            try:
                if task.startswith('gf'):
                    four(z,int(task[2:]))
                elif task.startswith('x'):
                    evaluate(z,XLEVEL[int(task[1:])])
                    export()
                elif task.startswith('r'):
                    real(z,LEVELS[int(task[1:])])
                else:raise ValueError(task)
                report()
            except Exception:
                msg=traceback.format_exc()
                failed.append((z,task,msg))
                put(f'v20ninepure_{z}_{task}_failure.json',dict(z=z,task=task,detail=msg))
                print('FAILED',z,task,msg,flush=True)
            print('DONE',z,task,round(time.perf_counter()-start,1),usage(),flush=True)
    if failed:raise RuntimeError([(z,task)for z,task,_ in failed])
if __name__=='__main__':
    run(sys.argv[1].split(','),tuple(map(float,sys.argv[2:]))or ANGLES)
