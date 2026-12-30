"""Offline regression of NS colour assembly, cuts, exchange and soft tests."""
import csv,json,sys
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from nsref import DATA,OUT,LD,LABELS,transform,casimirs,build,read_vv
from nsref_anomaly import slope
from nsref_delta import c40

def test_projection():
    for N in (2,3,4,5,9):
        for nf in (1,3,5,6):
            np.testing.assert_allclose(casimirs(N,nf)@transform(N,nf),np.ones(6),rtol=1e-14)
    with (OUT/'amplitude_qqg_color.csv').open() as f:
        rows=list(csv.DictReader(f))
    assert len(rows)==9
    for r in rows:
        a=np.array([LD(r[k+'_colored']) for k in 'ABCDEF'])
        b=np.array([LD(r[k+'_stripped']) for k in LABELS])
        np.testing.assert_allclose(transform()@a,b,rtol=2e-14,atol=1e-14)
    np.testing.assert_allclose(read_vv('eec',20).sum(axis=0),read_vv('moms',20)[0],rtol=1e-12)
    for cut in (6,7):
        np.testing.assert_allclose(read_vv('beta',20,cut).mean(axis=0),3*read_vv('moms',20,cut)[0],rtol=1e-12)

def test_soft():
    proof=json.loads((OUT/'nsref_kernel.json').read_text())
    assert len(proof['checks'])>=12 and set(proof['checks'].values())=={'0'}
    q=json.loads((OUT/'nsref_soft.json').read_text())
    assert q['setup_and_cuts']['setup_unchanged']
    assert q['setup_and_cuts']['cut_flags']==[1,0]
    assert len({tuple(x) for x in q['setup_and_cuts']['min_pairs_zero_based']})==6
    for row in q['soft_paths']:
        if row['x']==1e-8:
            assert abs(row['x2_times']['total']-row['target'])<1e-6
            assert abs(row['x2_times']['replace_by_leg'])<1e-6
    for row in q['other_soft']:
        if row['x']==1e-8 and row['layer']==5:
            assert abs(row['residual'])<5e-6
    pr=slope(100)['I0_dual_log_coeff']
    assert abs(pr+.1059351417022364)<1e-11
    x=np.geomspace(1e-1,1e-5,5)
    a=x/3
    d=(1-x)/3
    np.testing.assert_allclose(c40(d,d,d,a,a,a),(1-x)**2*(1+x)/(x**2*(2-x)**2),rtol=1e-12)
    np.testing.assert_allclose(c40(a,a,a,d,d,d),x**2*(2-x)/((1-x)**2*(1+x)**2),atol=1e-15)
    delta=json.loads((OUT/'nsref_delta.json').read_text())
    raw=np.array(delta['raw'])
    drift=np.diff(raw[:,:,0]-raw[:,:,2],axis=1).ravel()
    err=drift.std(ddof=1)/np.sqrt(len(drift))
    assert abs(drift.mean()+pr*np.log(10))<3*err
    assert abs(drift.mean()-delta['I0_change_between_cuts']['mean'])<1e-13

def test_exchange():
    x=np.genfromtxt(OUT/'nsref_exchange.csv',delimiter=',',names=True)
    q=json.loads((OUT/'nsref_exchange_raw.json').read_text())
    y=np.array(q['values'])
    assert y.shape==(q['rep'],9,3)
    np.testing.assert_allclose(x['NLO_identical'],y[:,:,0].mean(axis=0))
    z=y[:,:,1]+40/9*(x['known']-y[:,:,0])
    np.testing.assert_allclose(x['with_exact_constant'],z.mean(axis=0))
    np.testing.assert_allclose(x['with_exact_constant_err'],z.std(axis=0,ddof=1)/np.sqrt(len(z)))
    assert max(abs(x['NLO_pull']))<3 and max(abs(x['sym_diff']/x['sym_diff_err']))<3

def test_assembly():
    tables=build(DATA)
    for k,rows in tables.items():
        with (OUT/f'nsref_{k}.csv').open() as f:
            target=list(csv.DictReader(f))
        assert len(rows)==len(target)
        for a,b in zip(rows,target):
            for name,v in a.items():
                if isinstance(v,str):assert v==b[name]
                else:assert np.isclose(float(v),float(b[name]),rtol=1e-10,atol=1e-11)
    for r in tables['bins']+tables['moments']:
        assert np.isclose(sum(v*r[k] for v,k in zip(casimirs(),LABELS)),r['NS'],rtol=1e-10,atol=1e-9)
    assert max(abs(r['L6_VV_pull']) for r in tables['diagnostics'])<3
    for row in tables['Cpar']:
        assert row['MC_err']>0
    for pref in ('cut6_','cut7_'):
        v=tables['CF2Tnf_cut']
        assert abs(sum(r[pref+'total'] for r in v[5:])/9-3*v[0][pref+'total'])<1e-5

if __name__=='__main__':
    test_projection()
    test_soft()
    test_exchange()
    test_assembly()
    print('NS colour, common-grid, finite-cut, dual-soft and exchange checks passed')
