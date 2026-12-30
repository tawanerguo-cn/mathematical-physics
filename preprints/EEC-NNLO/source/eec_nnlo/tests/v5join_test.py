"""Aggregation and analytic counterterm regression. No expensive reruns."""
import sys,json,math
from pathlib import Path
import numpy as np
import mpmath as mp
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'src'))
from v5join import assemble,read,raw,csvrows
from v5soft_summary import all_data
from v5skew import formula
def run():
    d=assemble()
    tab=read('joined')
    assert len(d['grid'])==9 and len(d['moments'])==3
    assert max(map(abs,d['free5']['pull']))<2 and d['RV_replay']['replay']==51566
    assert abs(d['grid'][4]['D4_point']+34.2829)<.001
    rows=[raw('d5_'+t) for t in ('gate','delta','shell')]
    assert all(len(rows[i])==42 for i in range(3))
    assert all([a['seed'] for a in t]==list(range(824601,824643)) for t in rows)
    r=sum(np.array([b['avg'][:32] for b in t]) for t in rows)
    for k,p in enumerate(d['grid']):
        assert p['C_total']==p['D_point']=='INCOMPLETE'
        np.testing.assert_allclose([p['D5_probe'],p['D5_stat']],[r[:,k+9].mean(),r[:,k+9].std(ddof=1)/math.sqrt(42)],rtol=1e-10)
        np.testing.assert_allclose(p['D_probe'],tab['grid'][k]['D_probe'])
        np.testing.assert_allclose(p['D_probe'],sum(p[k] for k in ('D3_probe','D4_probe','D5_probe')))
    for j,p in enumerate(d['moments']):
        assert abs(p['D4']-p['D4_RQMC'])<2*p['D4_RQMC_stat']
        np.testing.assert_allclose(p['D5'],r[:,j+27].mean())
        np.testing.assert_allclose(p['I_FAf']/4+p['I_FFf_v3']/8,p['I_D'])
        np.testing.assert_allclose(p['I_FAf'],tab['moments'][j]['I_FAf'])
    np.testing.assert_allclose(d['moments'][0]['D3'],-37.76812980488886,rtol=1e-13)
    np.testing.assert_allclose(d['moments'][0]['SU3_nf5_3I_D'],-7026.278784568141)
    s=read('skew')
    with mp.workdps(32):
        assert abs(mp.mpf(s['exact'])-11*(56*mp.zeta(4)-22*mp.zeta(2)-mp.mpf(33)/2)/144)<1e-29
        for x in s['angles']:
            y=formula(x['z'])
            assert abs(y/mp.mpf(x['analytic'])-1)<1e-28 and abs(y/x['quad']-1)<2e-9
    assert s['rays'][-1]['worst_corrected']<2e-11 and abs(s['rays'][-1]['raw'])>3
    u=all_data()
    np.testing.assert_allclose(u['main']['avg'],read('soft')['main']['avg'])
    assert max(u['paired64']['max_shift_I0'])<1e-7
    assert max(abs(x) for x in u['main']['phase_pulls'])<3
    from v5strata import make
    from v5overlap_summary import vol
    k=make()
    for i,row in enumerate(k['rows']):
        np.testing.assert_allclose(row['estimate']['mean'],read('strata')['rows'][i]['estimate']['mean'])
        np.testing.assert_allclose(np.array(row['original'][0])+row['shift']['mean'],row['estimate']['mean'])
        np.testing.assert_allclose(vol(i+6,60),read('overlap')['volume_ref']['60'][i],rtol=1e-11,atol=0)
    np.testing.assert_allclose(k['rows'][1]['original'][0][0],d['moments'][0]['D5'])
    print('D layer: identical weights, QMC replicates, color, folded limit, soft measure and free-angle checks passed')
if __name__=='__main__':run()
