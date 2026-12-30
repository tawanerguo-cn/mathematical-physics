"""Assemble direct R, analytically matched faces and complete H5(no exchange)."""
from v20cmmix import *
from v20cmmix_counter import agg

def stats(x):
    return dict(mean=x.mean(0).tolist(),se=(x.std(0,ddof=1)/np.sqrt(len(x))).tolist())
def assemble(n,seed,mode,refname='v20cmmix_counter_18_15_32',cv=(0,0)):
    src=f'v20cmmix_num_{n}_{seed}_{mode}'
    cfg=read(refname);q=read(src)
    x=np.array([v['values']for v in q['rows']])
    inactive=x[:,0];b=x[:,1:].sum(1)
    direct=inactive+b+cfg['ap']+np.array(cfg['counter'])
    resolved=b+cfg['match']
    alt=inactive-cfg['resolved']
    score=resolved[:,4]+cv[0]*resolved[:,3]+cv[1]*resolved[:,2]
    blocks=dict(inactive=stats(inactive),endpoint=stats(x[:,1]),interior=stats(x[:,2]),
                difference=stats(alt),bulk=stats(b),direct=stats(direct),matched=stats(resolved),controlled=stats(score))
    print('direct',blocks['direct'],'matched',blocks['matched'],'controlled',blocks['controlled'],flush=True)
    return dict(samples=src,lower=refname,cv=cv,blocks=blocks,replicas=resolved.tolist(),scores=score.tolist(),
        peak_per_sample=np.array([v['peak']for v in q['rows']]).max(0).tolist())
if __name__=='__main__':
    n,seed,m=map(int,sys.argv[1:4]);cv=tuple(map(float,sys.argv[4:]))or (0,0)
    d=assemble(n,seed,m,cv=cv)
    save(f'v20cmmix_agg_{n}_{seed}_{m}',d)
