"""Read per-scramble data. Exact moments are held out, never imposed."""
from v6sing import root,np,zs,json
import csv

def read(name):
    return [json.loads(line) for line in (root/'data'/('v6sing_'+name+'.jsonl')).read_text().splitlines()]

def summary(save=True):
    vv=read('vv')
    assert [(a['n'],a['end'],a['tail']) for a in vv]==[(20,7,4),(28,7,4),(36,7,4),(36,8,4),(18,15,1)]
    mean={k:np.array(vv[-1]['vals'][k])[1:] for k in ['qqg','ggg']}
    shift=sum(abs(mean[k]-np.array(vv[-2]['vals'][k])[1:]) for k in mean)
    np.testing.assert_allclose(mean['qqg'][0],-0.2919677752830714/3,atol=2e-9)
    np.testing.assert_allclose(mean['ggg'][0],0.09585377534967532/3,atol=2e-9)
    cov={};stats={};half=0;seeds=set()
    for nm,src,n,m,s in [('qqgg','box',14,12,68820),('qqQQ','rv',14,12,68520),('qqQQg','rr',17,16,68120)]:
        data=read(src)
        assert [(r['seed'],r['power'],r['fn']) for r in data]==[(s+i,n,src) for i in range(m)]
        assert not seeds.intersection(range(s,s+m))
        seeds.update(range(s,s+m))
        a,b,c=[np.array([r[key] for r in data]) for key in ('value','half','peak')]
        assert np.isfinite([a,b,c]).all()
        if src=='box':
            r=read('box_replay')
            assert sum(row['role']=='edge' for row in r)==m
            assert len(set((row['seed'],row['index']) for row in r))==len(r)
            before=a.copy()
            for row in r:
                j=row['seed']-s
                assert 0<=j<m
                change=(np.array(row['after'])-np.array(row['before']))/2**n
                a[j]+=change
                if row['index']<2**(n-1):b[j]+=2*change
                c[j]=np.maximum(c[j],abs(np.array(row['after'])))
            replay=dict(count=len(r),after_minus_before=(a-before).mean(0)[2:].tolist(),
                overlap_worst=max(float(np.max(abs(np.array(row['after'])-np.array(row['before']))/(1+abs(np.array(row['after']))))) for row in r if row['role']=='edge'),
                max_extra_scaled_gap=max(row.get('extra_scaled_gap',0.) for row in r))
        x=a[:,2:]
        mean[nm]=x.mean(0)
        cov[nm]=np.cov(x.T,ddof=1)/m
        half=half+(x-b[:,2:]).mean(0)
        stats[nm]=dict(volume=a[:,0].mean(),volume_se=a[:,0].std(ddof=1)/m**.5,
            inclusive=a[:,1].mean(),inclusive_se=a[:,1].std(ddof=1)/m**.5,
            peak_to_total_upper=(c[:,2:].max(0)/(m*2**n)).tolist(),cov=cov[nm].tolist())
        assert abs(stats[nm]['volume']-1/12)<.0005
    total=sum(mean.values());err=np.sqrt(np.diag(sum(cov.values())))
    base=json.loads((root/'results/singlet_moments.json').read_text())['Cpar']
    pull=(total[0]-base['S']/3)/np.hypot(err[0],base['se']/3)
    assert abs(pull)<5
    rows=[]
    for i,z in enumerate(['I0',*zs]):
        row=dict(obs=z,S=total[i],S_se=err[i],ggg=mean['ggg'][i],qqg=mean['qqg'][i])
        for k,v in cov.items():
            row[k]=mean[k][i];row[k+'_se']=v[i,i]**.5
        row['VV_abs_grid_change']=shift[i]
        rows.append(row)
    meta=dict(columns=['I0']+zs.tolist(),h=1.,normalization='stripped kappa, Born, a^3, mu=Q',
        heldout_I0=dict(reference=base['S']/3,se=base['se']/3,pull=pull),
        per_cut=stats,box_replay=replay,total_cov=sum(cov.values()).tolist(),full_minus_first_half=half.tolist())
    if save:
        with (root/'results/v6sing.csv').open('w',newline='') as stream:
            w=csv.DictWriter(stream,fieldnames=rows[0].keys())
            w.writeheader();w.writerows(rows)
        (root/'results/v6sing_check.json').write_text(json.dumps(meta,indent=2)+'\n')
    return rows,meta

if __name__=='__main__':
    import sys
    rows,meta=summary('--check' not in sys.argv)
    for r in rows:print(r['obs'],r['S'],r['S_se'],r['VV_abs_grid_change'])
    print(meta['heldout_I0'])
    if '--check' in sys.argv:
        stored=list(csv.DictReader((root/'results/v6sing.csv').open()))
        assert len(stored)==len(rows)
        for a,b in zip(stored,rows):
            assert a['obs']==str(b['obs'])
            for k,v in b.items():
                if k!='obs':np.testing.assert_allclose(float(a[k]),v,atol=1e-12,rtol=1e-12)
