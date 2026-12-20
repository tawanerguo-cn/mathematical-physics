"""Replay the nine-angle sums from independent component checkpoints."""
import v20rfseven_guard as guard
if __name__=='__main__':guard.install(930)
from v20ninepure import get,put,pure,stage,np,NINE,ANGLES,comp
from math import fsum
def check(total):
    assert total['complete']and total['exchange_corrected'] and len(total['points'])==9
    tab={}
    old=get('v20pure_three.json')['points']
    x=get('v20ninepure_exchange.json')['points']
    compx=get(total['exchange_source'])
    raw=get(compx['source'])
    replica=np.array([r['prefix']for r in raw['replicas']])[:,-1,:9,:]
    sx=replica[:,:,0]+replica[:,:,2]
    cx=np.cov(sx,rowvar=False)/len(sx)
    np.testing.assert_allclose(cx,np.array(compx['shift_covariance'])[::3,::3],rtol=1e-12,atol=1.e-10)
    np.testing.assert_allclose(cx+np.array(compx['old_covariance'])[::3,::3],total['exchange_covariance'],rtol=1e-12,atol=1.e-10)
    for block in total['GG_covariance']:
        b=np.array([total['points'][p]['GG_replicas']['values']for p in block['angles']])
        np.testing.assert_allclose(np.atleast_2d(np.cov(b))/b.shape[1],block['covariance_of_mean'])
    for j,z in enumerate(NINE):
        k=str(z)
        a=total['points'][k]
        vals=[a[h]for h in ('H3','H4','H5_3g','H5_exchange')]
        assert float(get('v20hard.json')['points'][k]['total'][0])==a['H3']
        assert x[k]['total'][0]==a['before_exchange_shift']['H5_exchange']
        assert abs(x[k]['total'][0]+sx[:,j].mean()-a['H5_exchange'])<1.e-8
        assert abs(a['exchange_shift']+a['before_exchange_shift']['total']-a['total'])<1.e-8
        assert abs(a['diagnostic']['exchange_stderr']**2-x[k]['stderr'][0]**2-cx[j,j])<1.e-8
        assert abs(a['diagnostic']['random_stderr']**2-a['diagnostic']['exchange_stderr']**2-a['diagnostic']['GG_stderr']**2)<1.e-8
        assert abs(fsum(vals)-a['total'])<1.e-8
        if z not in ANGLES:
            assert old[k]['FFF']==a['before_exchange_shift']['total']
            tab[k]=dict(original=old[k]['FFF'],exchange_shift=a['exchange_shift'],total=a['total'])
            continue
        core=a['real_levels']
        assert len(core)>=2
        r=get(core[-1]['source'])
        order=r['settings']
        h=f"v20ninepure_{k}_"
        meshes=[get(d['source'])for d in core]
        assert all(d['z']==z for d in meshes)
        assert all(np.isfinite(d['H5_no_exchange']).all()for d in meshes)
        assert r['H5_no_exchange'][-1]==a['H5_3g']
        run=r['real']
        B=np.asarray(r['subtraction']['sum'])
        residual=B+np.array([run[g]for g in ('PP','PG_low','PG_high','GG')]).sum(0)
        assert np.max(np.abs(residual-r['H5_no_exchange']))<1.e-8
        # Re-use per-shift rows, with no second soft addition.
        if 'gg_profile'in r:
            profile=get(r['gg_profile'])
            p=profile['m'];b=len(profile['seeds'])
            ys=[np.array(get(h+f'gglog_{p}_{j}.json')['rows']).sum(0)for j in profile['seeds']]
        else:
            p,b,s=order[7:]
            ys=[np.array(get(h+f'gg_{p}_{s+j}.json')['rows']).sum(0)for j in range(b)]
        assert np.max(np.abs(np.mean(ys,0)+r['gg_soft']-np.array(run['GG'][1:])))<1.e-8
        ggerr=np.std(ys,axis=0,ddof=1)[-1]/b**.5
        assert abs(ggerr-r['gg_se'][-1])<1.e-10
        h4=a['H4_levels']
        src=h4['grids'][-1]['source']
        bulk=h4['grids'][-1]['bulk']
        if isinstance(src,list):
            assert [get(f)['bulk']for f in src]==bulk
        u=fsum([*bulk,*h4['face_levels'][-1]['values']])-sum(h4['ct'])
        assert abs(u-a['H4'])<1.e-7,(k,u,a['H4'])
        # Crossed-current exchange is colour-null before and after matching.
        ex=get(a['exchange_levels'][-1]['source'])
        base=np.asarray(ex['local'])[:,-1,:]
        mat=np.mean(base,axis=0)+np.asarray(ex['transfer']['H4'])+np.asarray(ex['transfer']['H3'])
        null=float(np.max(abs(base@np.array([1.,2.,4.]))))
        assert max(abs(mat-x[k]['total']))<1.e-8 and null<1.e-6
        assert max(abs(base.std(0,ddof=1)/len(base)**.5-x[k]['stderr']))<1.e-8
        # PP and PG leading poles compare with the split three-parton moment.
        with pure.mp.workdps(28):
            m=pure.tree(pure.mp.mpf(k),0,split=True)
        P=float(m[0]);G=float(m[1]+m[2])
        lead=dict(pp=run['PP'][0]-2*P,pg=run['PG_low'][0]+run['PG_high'][0]-2*G,
                  gg=run['GG'][1]-8*G/3)
        assert max(map(abs,lead.values()))<1.e-7
        tab[k]=dict(total=a['total'],exchange_shift=a['exchange_shift'],leading_pole_errors=lead,exchange_colour_relation=null,
                    four_terms=vals,gg_se=ggerr,nu_residual=residual[:4].tolist())
    return tab
if __name__=='__main__':
    result=check(get('v20nine_FFF.json'))
    put('v20ninepure_check.json',result)
    for z,d in result.items():print(z,d['total'],d.get('leading_pole_errors'))
