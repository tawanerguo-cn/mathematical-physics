"""Restartable single-thread driver. Completed groups are never recomputed."""
from v20r00 import *
from v20r00_sum import merge
import traceback

def process(rows,limit=0,show=False):
    for i in rows:
        if (results/f'v20r00_{i:02d}_{limit}.json').is_file():continue
        N,E=list(groups())[i]
        plan=best(N,E)
        print('job',i,N,E,plan,flush=True)
        if not plan:continue
        try:
            run(i,limit,show)
            merge(limit)
        except Exception:
            traceback.print_exc()
        gc.collect()
    merge(limit)

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('ids',nargs='*',type=int)
    p.add_argument('-n',type=int,default=0)
    p.add_argument('--show',action='store_true')
    a=p.parse_args()
    process(a.ids or range(len(groups())),a.n,a.show)
