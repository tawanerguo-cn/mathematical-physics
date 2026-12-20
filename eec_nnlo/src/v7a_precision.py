"""Full low-cut replays for the first seeds and two peak-bearing seeds."""
from v7a_windows import measure,draws,ROOT,WORK,np,json,sys
from v7a_window_table import ARC,gzip
SEEDS=(7200,7322,7357,7400)
def one(seed):
    group=(seed-7200)//100
    x=draws(seed,16)
    y=measure(16,x,group);N=len(y)
    assert np.isfinite(y).all()
    z=y[:,2:]/N
    m=y[:,0]
    full=np.array([z[(m>10.**-k)&(m<=10.**(1-k))].sum(0) for k in range(7,11)])
    selective=next(json.loads(t) for t in gzip.decompress(ARC.read_bytes()).splitlines() if json.loads(t)['seed']==seed)
    delta=full-np.array(selective['shells'])
    obj=dict(seed=seed,active=int(np.sum((m>1e-10)&(m<=1e-6))),
             full=full.sum(0).tolist(),diff=delta.sum(0).tolist(),abs_shell_diff=np.sum(abs(delta),0).tolist())
    (WORK/f'precision_{seed}.json').write_text(json.dumps(obj)+'\n')
    return obj
def combine():
    data=[json.loads((WORK/f'precision_{s}.json').read_text()) for s in SEEDS]
    out=dict(seeds=data,max_shell_difference=np.max([x['abs_shell_diff'] for x in data],0).tolist())
    (ROOT/'results/v7a_precision.json').write_text(json.dumps(out,indent=1)+'\n')
    print(out['max_shell_difference'])
if __name__=='__main__':
    if len(sys.argv)==1:combine()
    else:
        for s in map(int,sys.argv[1:]):print(one(s),flush=True)
