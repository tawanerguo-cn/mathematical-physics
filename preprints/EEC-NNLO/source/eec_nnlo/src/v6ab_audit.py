"""Reevaluate every counterterm normalization warning with extended precision."""
import json,gzip
from v6ab_scan import np,qmc,trial,ROOT
def run(suffix=""):
    d=json.loads(gzip.decompress((ROOT/('data/v6ab'+suffix+'.json.gz')).read_bytes()))
    report=[]
    for rows in d.values():
        for r in rows:
            if not r['flags']:continue
            n,m,seed,p=r['n'],r['precision'],r['seed'],r['power']
            assert (m,n%10)==(8,5)
            x=qmc.Sobol(9,seed=seed).random_base2(p)
            cut=1e-7 if suffix else 1e-6
            y=trial(n,m,x,cut)
            i=y[:,-1]>0
            alt=trial(n,10,x[i],cut)
            assert not alt[:,-1].any()
            diff=np.abs(y[i,2:-1]-alt[:,2:-1])/len(x)
            report.append(dict(seed=seed,n=n,indices=np.where(i)[0].tolist(),power=p,
                           abs_change_per_replica=diff.sum(0).tolist()))
    (ROOT/('results/v6ab'+suffix+'_audit.json')).write_text(json.dumps(report,indent=1)+'\n')
    print(report)
def shell_replay(seed):
    x=qmc.Sobol(6,seed=seed).random_base2(15)
    y=trial(24,10,x,1e-7)
    i=np.unique(np.argsort(-abs(y[:,2:22]),axis=0)[:4])
    p=trial(24,16,x[i],1e-7)
    diff=np.abs(p-y[i])[:,2:22]/len(x)
    out=dict(seed=seed,indices=i.tolist(),sum_abs=diff.sum(0).tolist())
    (ROOT/f'build/v6ab/quad{seed}.json').write_text(json.dumps(out))
    print(seed,len(i),np.max(diff.sum(0)),flush=True)
if __name__=='__main__':
    import sys
    if len(sys.argv)==1:run();run('_shell')
    elif sys.argv[1]=='collect':
        rows=[json.loads((ROOT/f'build/v6ab/quad{i}.json').read_text()) for i in (6400,6401,6402)]
        (ROOT/'results/v6ab_shell_quad.json').write_text(json.dumps(rows,indent=1)+'\n')
    elif sys.argv[1]=='shell':run('_shell')
    else:shell_replay(int(sys.argv[1]))
