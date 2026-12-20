"""Compute and audit the Born-normalized full C_F^2 T_F n_f C parameter."""
from v20cmab_sum import *
from v20cmab_polish import select
import csv

def previous(value):
    d=read('audit3_summary')['dual']
    row=next(x for x in csv.DictReader((dest/'v6ff.csv').read_text(encoding='utf8').splitlines())if x['obs']=='I0')
    means={'audit3_summary.json dual':(d['mean'][0],d['se'][0]),
           'v6ff.csv I0 times three':(3*float(row['FFf']),3*float(row['FFf_se']))}
    return {k:dict(mean=m,se=e,difference=value-m,in_old_se=(value-m)/e)for k,(m,e)in means.items()}

def profile_keys(k,stage):
    name='gluon'if k=='g'else k
    return {int(j)for j in read('v20cmab_refine_'+name+'_'+stage)}

def roughness(keys,K):
    """L1 of the latest *distinct* configuration change, chart and channel resolved."""
    N=0
    rows={}
    for k,name in [('P','P'),('q','q'),('g','gluon')]:
        d=part(name,'22_fine')
        change=np.zeros_like(d[:,:,0])
        strata=np.zeros(len(change),dtype=int)
        prev='22_fine'
        for i,t in enumerate(keys):
            label='ref:'+'+'.join(keys[:i+1])
            a=part(name,label)
            ids=profile_keys(k,t)
            if i:
                assert ids==set(select(k,K[i],prev0,prev)),(k,t,len(ids),len(select(k,K[i],prev0,prev)))
            ii=sorted(ids)
            change[ii]=a[ii,:,-1]-d[ii,:,-1]
            strata[ii]=i
            prev0,prev=prev,label
            d=a
        rows[name]={t:dict(final_charts=int((strata==i).sum()),
                     altered_charts=len(profile_keys(k,t)),change=float(change[strata==i].sum()),
                     l1=float(abs(change[strata==i]).sum()))for i,t in enumerate(keys)}
        rows[name].update(l1=float(abs(change).sum()),max=float(abs(change).max()))
        N+=rows[name]['l1']
    four=sum(abs(part(k,'26')[:,:limit,-1]-part(k,'20')[:,:limit,-1]).sum()for k,limit in [('T',2),('H',3)])
    ex=read('v20cmab_exchange')
    x=ex['rows']
    n=max(r['config'][0]for r in x)
    a,b=sorted((r for r in x if r['config'][0]==n),key=lambda r:r['config'][2])
    assert a['X']==ex['value']and b['config'][2]==1
    pre=max((r for r in x if r['config'][0]<n and r['config'][2]==0),key=lambda r:r['config'][0])
    cross=2*abs(a['X']-b['X'])
    step=2*abs(a['X']-pre['X'])
    return dict(five=N,four=four,exchange_cross=cross,exchange_step=step,
        l1=N+four+cross,including_exchange_step=N+four+max(cross,step),by_chart=rows,
        definition='For each real chart and channel take the last two distinct maps/orders and sum absolute changes of finite parts. Add the H and transfer chart changes from 20 to 26, and twice the difference of exchange coordinates at the highest common order. The second diagnostic takes the larger exchange change including the previous order. These are sensitivity measures, not standard errors or certified bounds.')

def build(thresholds):
    keys=['first','focus','focus2','focus3'][:len(thresholds)+1]
    labels=['11','17_scaled','22_fine','ref:rank']+['ref:'+'+'.join(keys[:j+1])for j in range(len(keys))]
    runs=[assemble(k)for k in labels]
    final=runs[-1]
    exact,poles=inputs()
    fifth=final['real'][-1]
    fourth=final['virtual'][-1]
    assert abs(sum(final['terms'].values())-final['value'])<2e-12
    assert abs(fifth+fourth+final['terms']['base']-final['value'])<2e-12
    diagnostics=roughness(keys,[0]+thresholds)
    angle=read('v20cmab_anglecheck')
    return dict(normalization='Born, a=alpha_s(Q)/(2*pi), coefficient of a^3 C_F^2 T_F n_f, 6 int_0^1 z(1-z) C_FFf(z) dz',
        value=final['value'],stability=diagnostics,terms=final['terms'],
        coefficients='orders -7 through 0 in the common mass Mellin variable nu',
        virtual_H=fourth,real_including_mass_conversion=fifth,
        exact={k:str(v)for k,v in exact.items()},expected_poles={k:str(v)for k,v in poles.items()},
        final=final,runs=runs,thresholds=thresholds,angles=dict(count=sum(len(d['scaled'])for d in angle['rows']),
        max_scaled=max(max(d['scaled'])for d in angle['rows'])),older_sampling_for_comparison=previous(final['value']))

if __name__=='__main__':
    verify_exact()
    d=build(list(map(float,sys.argv[1:])))
    write('v20cmab_total',d)
    for run in d['runs']:
        print(run['five'],run['value'],max(map(abs,run['real_residual'])))
    print(json.dumps({k:d[k]for k in ('value','stability','terms','older_sampling_for_comparison')},indent=2))

