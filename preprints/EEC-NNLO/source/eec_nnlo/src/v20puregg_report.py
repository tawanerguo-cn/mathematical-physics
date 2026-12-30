"""Reduced GG. Keep every scramble and its independent sector means."""
from v20puregg import *

path=ROOT/'results/v20puregg.json'


def summarize(tab):
    groups={}
    for q in tab['samples']:
        C=q['cfg']
        h=(C['mode'],C['power'],C['m'])
        groups.setdefault(h,[]).append(q['values'])
    out=[]
    for (mode,power,m),seq in groups.items():
        if len(seq)<2:continue
        a=np.array(seq)
        out.append(dict(mode=mode,power=power,m=m,count=len(seq),mean=a.mean(0).tolist(),
                        scramble_se=(a.std(0,ddof=1)/len(a)**.5).tolist()))
    tab['groups']=out
    if out:
        best=max(out,key=lambda v: (bool(v['mode']&8),v['m'],v['count']))
        tab.update(mean=best['mean'],scramble_se=best['scramble_se'])
        tab['values']=[tab['triple_prediction'],tab['double_checks'][-1]['value'],*tab['mean'][2:]]


def update(m=14,n=8,seed=3811,power=3,mode=7,tiny=1e-40,z=.5):
    from v20pure import tree,mp
    path=ROOT/'results'/('v20puregg.json' if z==.5 else f'v20puregg_{z}.json')
    with mp.workdps(50):
        ref=float(8*sum(tree(mp.mpf(z),mp.mpf(0),split=True)[1:])/3)
    base=soft_base(z)
    assert abs(ref-base[0])<1e-8
    tab=json.loads(path.read_text(encoding='utf8')) if path.exists()else dict(
        z=z,powers=list(range(-3,1)),triple_prediction=ref,
        soft_base=base.tolist(),double_checks=[],samples=[])
    if not tab['double_checks']:
        for q in (10,20,32):
            y=leading(q,z=z)
            tab['double_checks'].append(dict(n=q,parts=y.tolist(),value=y.sum()+base[1]))
    if not any(q.get('smooth')for q in tab['double_checks']):
        for q in (16,22,32):
            y=leading(q,smooth=True,z=z)
            tab['double_checks'].append(dict(n=q,smooth=True,parts=y.tolist(),value=y.sum()+base[1]))
    now=time.perf_counter()
    for j in range(n):
        cfg=dict(m=m,seed=seed+j,power=power,mode=mode,tiny=tiny)
        if any(r['cfg']==cfg for r in tab['samples']):continue
        x=qmc.Sobol(7,scramble=True,seed=seed+j).random_base2(m)
        y=batch(x,tiny=tiny,power=power,mode=mode,z=z)
        k=y.mean(axis=0)
        v=k.sum(0)+(base if mode&2 else 0)
        print(cfg,v,round(time.perf_counter()-now,2),flush=True)
        tab['samples'].append(dict(cfg=cfg,parts=k.tolist(),values=v.tolist()))
        summarize(tab)
        path.write_text(json.dumps(tab,indent=2,allow_nan=False)+'\n',encoding='utf8')
    if 'mean'in tab:print(tab['mean'],tab['scramble_se'],flush=True)


if __name__=='__main__':
    import sys
    update(*map(int,sys.argv[1:6]),z=float(sys.argv[6]) if len(sys.argv)>6 else .5)
