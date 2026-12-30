"""Additional checks on the untruncated Gs block and higher finite orders."""
from s4m3_check import *
from s4m3 import value,mp
def run():
    z='0.5'
    N=6
    data=[json.loads(path(i,i,i).read_text()) for i in range(1,N+1)]
    x=np.array([[float(d['nine_z'][z]['sum'][k]) for k in ('same','cross')] for d in data])
    mp.dps=65
    v=value(data[-1],z)
    err=max(abs(mp.mpf(data[-1]['nine_z'][z]['sum'][k])-v['sum'][k]) for k in ('same','cross'))
    print('working precision',err,flush=True)
    assert err<mp.mpf('1e-36')
    # The direct angular rule at N=6 is shared by all six truncations.
    y=GL(float(z),N)
    diff=abs(x-y)
    print('higher-order finite check',diff.max(),flush=True)
    assert diff.max()<1.e-13
    out=dict(finite_z05=dict(precision_error=str(err),absolute_error=diff.tolist(),series=x.tolist(),direct=y.tolist()))
    seeds=[549316+i for i in range(16)]
    power=17
    old=json.loads((ROOT/'results/s4m3_check.json').read_text())['untruncated']
    tab=out['untruncated']={}
    out.update(power=power,seeds=seeds,columns=['same','cross','both'])
    for z in (ROOT/'data/nine_z.txt').read_text().split():
        b=[]
        for i in seeds:
            v=qmc.Sobol(4,scramble=True,seed=i).random_base2(power)
            b.append(np.stack([fast(float(z),w) for w in np.array_split(v,4)]).mean(axis=0))
        mu=np.mean(b,axis=0)
        se=np.std(b,axis=0,ddof=1)/len(seeds)**.5
        pull=(mu-old[z]['mean'])/np.hypot(se,old[z]['se'])
        tab[z]=dict(mean=mu.tolist(),se=se.tolist(),pull=pull.tolist())
        print(z,mu[-1],se[-1],pull[-1],flush=True)
        (ROOT/'results/s4m3_limit.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':run()
